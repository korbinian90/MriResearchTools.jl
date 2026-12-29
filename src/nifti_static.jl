# NIfTI reading and writing with statically known types.
#
# `niread` decides the element type of a volume from the file header at run time,
# which cannot be compiled with `juliac --trim`. The readers here return Float32 arrays
# with five dimensions. The values match what `readphase` and `readmag` produce.

@generated function _copy_header(x::H) where H<:NIfTI.NIfTIHeader
    return Expr(:new, H, (:(getfield(x, $i)) for i in 1:fieldcount(H))...)
end
Base.copy(x::NIfTI.NIfTIHeader) = _copy_header(x)

# Everything after reading works on a NIfTI-1 header, whose type is known statically
_nifti1(hdr::NIfTI.NIfTI1Header) = hdr
function _nifti1(h::NIfTI.NIfTI2Header)
    maximum(h.dim) <= typemax(Int16) || throw(ArgumentError("NIfTI-2 files with more than $(typemax(Int16)) voxels in one dimension are not supported"))
    zeros8(n) = ntuple(_ -> 0x00, n)
    return NIfTI.NIfTI1Header(NIfTI.SIZEOF_HDR1, zeros8(Val(10)), zeros8(Val(18)), 0, 0, 0,
        h.dim_info, h.dim, h.intent_p1, h.intent_p2, h.intent_p3, h.intent_code,
        h.datatype, h.bitpix, h.slice_start, h.pixdim, NIfTI.SIZEOF_HDR1 + 4, h.scl_slope, h.scl_inter,
        h.slice_end, h.slice_code, h.xyzt_units, h.cal_max, h.cal_min, h.slice_duration, h.toffset, 0, 0,
        h.descrip, h.aux_file, h.qform_code, h.sform_code,
        h.quatern_b, h.quatern_c, h.quatern_d, h.qoffset_x, h.qoffset_y, h.qoffset_z,
        h.srow_x, h.srow_y, h.srow_z, h.intent_name, NIfTI.NP1_MAGIC)
end

"""
    loadheader(filename)

The header of `filename` as a NIfTI-1 header, read without the data. See [`loadnii`](@ref).
"""
loadheader(filename) = _nifti1(niread(filename, NIfTI.NIfTIHeader))

# Calls `f(raw, header)` with the stored values as Float32 and returns its result
# together with the header of the file. The header scaling is cleared afterwards:
# `f` applies it to the data, and a header that still carried it would scale the
# data a second time when written out with it.
function _read_nii(f::F, filename) where F
    hdr = loadheader(filename) # `niread` adapts its header to the Float32 data
    data = f(niread(filename, NIVolume{Float32,5}).raw, hdr)
    hdr.scl_slope = 1
    hdr.scl_inter = 0
    return data, hdr
end

function _slope_inter(hdr)
    slope = hdr.scl_slope == 0 ? 1f0 : hdr.scl_slope # slope of 0 is always wrong
    return slope, hdr.scl_inter
end

# raw * slope + inter in place, which is what indexing a NIVolume computes
function _scale!(raw::Array{Float32,5}, slope::Float32, inter::Float32)
    slope == 1 && inter == 0 && return raw
    return raw .= raw .* slope .+ inter
end

"""
    loadnii(filename) -> (data, header)

Reads a NIfTI file into a `Float32` array with five dimensions, `(x, y, z, echo,
channel)` with size 1 for the dimensions the file does not have, and returns it
with the file header, that of a NIfTI-2 file converted to NIfTI-1. The header scaling is applied to the data and cleared in
the returned header, so the header describes the data and can be passed to
[`savenii`](@ref) as it is. Unlike `niread`, the element type of the
result does not depend on the file, which is what static compilation with
`juliac --trim` requires.

See also [`loadphase`](@ref), [`loadmag`](@ref), [`loadheader`](@ref).
"""
loadnii(filename) = _read_nii(filename) do raw, hdr
    # a slope of 0 means the data is not scaled, as NIfTI.jl reads it
    hdr.scl_slope == 0 ? _scale!(raw, 1f0, 0f0) : _scale!(raw, hdr.scl_slope, hdr.scl_inter)
end

"""
    loadphase(filename; rescale=true, fix_ge=false) -> (phase, header)

[`readphase`](@ref) as a `Float32` array with five dimensions, see [`loadnii`](@ref).
"""
function loadphase(filename; rescale=true, fix_ge=false)
    return _read_nii(filename) do raw, hdr
        slope, inter = _slope_inter(hdr)
        if rescale
            minr, maxr = approxextrema(raw)
            minp, maxp = minmax(Float32(minr * slope + inter), Float32(maxr * slope + inter))
            if !isapprox(maxp - minp, 2π; atol=0.1) # rescaling required
                minr, maxr = Float32.((minr, maxr))
                if isapprox(maxr - minr, 2π; atol=0.1) # no rescaling required, but header wrong
                    slope, inter = 1f0, 0f0
                else
                    slope = Float32(2pi / (maxr - minr))
                    inter = Float32(-pi - minr * slope)
                end
            end
        end
        if fix_ge
            fix_ge_phase!(raw)
            slope = -slope # phase is inverted
        end
        _scale!(raw, slope, inter)
    end
end

"""
    loadmag(filename; rescale=false) -> (mag, header)

[`readmag`](@ref) as a `Float32` array with five dimensions, see [`loadnii`](@ref).
"""
function loadmag(filename; rescale=false)
    return _read_nii(filename) do raw, hdr
        slope, inter = _slope_inter(hdr)
        if rescale
            mini, maxi = Float32.(approxextrema(raw))
            slope = 1 / (maxi - mini)
            inter = -mini * slope
        end
        _scale!(raw, slope, inter)
    end
end

# niupdate checks the size and type, before the file is opened and emptied
_niwrite(filepath, header, image) = _niwrite(filepath, NIVolume(copy(header), image))
function _niwrite(filepath, vol)
    if eltype(vol.raw) === Bool
        vol.header.datatype = 1 # one bit per voxel, NIfTI.jl may store UInt8 without it
    end
    return niwrite(filepath, NIfTI.niupdate(vol))
end

# Converts to the output element type and writes. One statically resolvable call
# per NIfTI element type, so that a compiled program does not need to dispatch
# on a type that is only known at run time.
_write_as(filepath, header, image, ::Nothing) = _niwrite(filepath, header, image)
function _write_as(filepath, header, image, T::Type)
    T === eltype(image) && return _niwrite(filepath, header, image)
    T === Float32 && return _niwrite(filepath, header, Float32.(image))
    T === Float64 && return _niwrite(filepath, header, Float64.(image))
    T === UInt8 && return _niwrite(filepath, header, UInt8.(image))
    T === Int16 && return _niwrite(filepath, header, Int16.(image))
    T === Int32 && return _niwrite(filepath, header, Int32.(image))
    T === Int64 && return _niwrite(filepath, header, Int64.(image))
    T === Int8 && return _niwrite(filepath, header, Int8.(image))
    T === UInt16 && return _niwrite(filepath, header, UInt16.(image))
    T === UInt32 && return _niwrite(filepath, header, UInt32.(image))
    T === UInt64 && return _niwrite(filepath, header, UInt64.(image))
    T === ComplexF32 && return _niwrite(filepath, header, ComplexF32.(image))
    T === ComplexF64 && return _niwrite(filepath, header, ComplexF64.(image))
    T === Bool && return _niwrite(filepath, header, Bool.(image))
    throw(ArgumentError("NIfTI cannot store this element type"))
end
