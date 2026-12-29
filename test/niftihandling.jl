@testitem "niftihandling" begin
# Read and properly scale phase
fn_phase = "data/small/Phase.nii"
phase_nii = readphase(fn_phase)
@test maximum(phase_nii) ≈ π atol=2e-3
@test minimum(phase_nii) ≈ -π atol=2e-3

# Read and normalize mag
fn_mag = "data/small/Mag.nii"
mag_nii = readmag(fn_mag; rescale=true)
@test 1 ≤ maximum(mag_nii) ≤ 2
@test 0 ≤ minimum(mag_nii) ≤ 1

fn_mag_gz = "data/small/Mag.nii.gz"
@test all(readmag(fn_mag_gz) .== readmag(fn_mag))

# Test int16 rescale
fn_int16 = "data/small/int16.nii"
int16_nii = readmag(fn_int16)
int16_nii[:]
int16p_nii = readphase(fn_int16)
int16p_nii[:]

# Test GE fix for crash
readphase(fn_phase; fix_ge=true)
readphase(fn_int16; fix_ge=true)

function header_test(hdr, hdr2)
    @test hdr.scl_inter == 0
    @test hdr.scl_slope == 1
    @test hdr.dim == hdr2.dim
end
# similar
header_test(similar(mag_nii.header), mag_nii.header)
# header
header_test(header(mag_nii), mag_nii.header)
header_test(header(phase_nii), phase_nii.header)

# savenii
fn_temp = tempname()
mag = Float32.(mag_nii)
savenii(mag, fn_temp)
mag2 = niread(fn_temp)
@test mag == mag2

dir_temp = tempdir()
savenii(mag, "name", dir_temp)
@test isfile(joinpath(dir_temp, "name.nii"))

dir_temp = tempdir()
savenii(mag, "name2.nii", dir_temp)
@test isfile(joinpath(dir_temp, "name2.nii"))

dir_temp = tempdir()
savenii(mag, "name3.nii.gz", dir_temp)
@test isfile(joinpath(dir_temp, "name3.nii.gz"))

@test filesize(joinpath(dir_temp, "name2.nii")) != filesize(joinpath(dir_temp, "name3.nii.gz")) > 0

rm.(joinpath.(dir_temp, ["name.nii", "name2.nii", "name3.nii.gz"]))

end

@testitem "savenii output type" begin
# niread is exported by MriResearchTools, so this needs no NIfTI test dependency.
# What savenii writes is decided by the eltype of the array it hands to niwrite -
# a header's own datatype is discarded - so this is the one place the output type
# is controlled, for every package that writes through it.
d = mktempdir()
ondisk(img; kw...) = niread(savenii(img, joinpath(d, "t.nii"); kw...))

# Float64 results are written as Float32: half the file, no less information.
v = ondisk(rand(Float64, 6, 6, 3))
@test eltype(v.raw) === Float32
@test v.header.bitpix == 32
# ... and the values are exactly the narrowed originals, not something rescaled.
a = rand(Float64, 6, 6, 3)
@test niread(savenii(a, joinpath(d, "vals.nii"))).raw == Float32.(a)

@test eltype(ondisk(rand(Float32, 6, 6, 3)).raw) === Float32   # already right, untouched
@test eltype(ondisk(rand(ComplexF64, 6, 6, 3)).raw) === ComplexF32

# Masks go out as UInt8, a quarter of the bytes. datatype and bitpix have to
# agree, which is what the NIfTI 0.6.3 lower bound is for: readers outside Julia
# trust bitpix, and before that fix this array was written as datatype 2 with
# bitpix 32. The values must still be exactly 0 and 1.
m = rand(Bool, 6, 6, 3)
w = ondisk(m)
@test eltype(w.raw) === UInt8
@test w.header.datatype == 2
@test w.header.bitpix == 8
@test (w.raw .> 0) == m
@test all(x -> x == 0 || x == 1, w.raw)
# Only Bool is a mask. A UInt8 array carries values, so it keeps the float path.
@test eltype(ondisk(rand(UInt8, 6, 6, 3)).raw) === Float32

# Both escape hatches.
v = ondisk(rand(Float64, 6, 6, 3); datatype=nothing)
@test eltype(v.raw) === Float64 && v.header.bitpix == 64
v = ondisk(Float64.(rand(0:4, 6, 6, 3)); datatype=Int32)
@test eltype(v.raw) === Int32

# No copy when the array is already the target type.
x = rand(Float32, 4, 4, 2)
@test MriResearchTools.to_output_type(x, Float32) === x
end


@testitem "static NIfTI" begin
    using MriResearchTools.NIfTI
    fn_phase = "data/small/Phase.nii"
    fn_mag = "data/small/Mag.nii"
    fn_int16 = "data/small/int16.nii"

    # the loaders return what readphase, readmag and niread return, as Float32 with five dimensions
    for (fn, read, load) in ((fn_phase, readphase, loadphase), (fn_mag, readmag, loadmag), (fn_phase, niread, loadnii),
                             (fn_int16, readphase, loadphase), (fn_int16, readmag, loadmag), ("data/small/Mag.nii.gz", readmag, loadmag))
        vol = read(fn)
        a, hdr = load(fn)
        @test a isa Array{Float32,5}
        @test size(a) == (size(vol)..., ntuple(_ -> 1, 5 - ndims(vol))...)
        @test all(Float32.(vol) .== reshape(a, size(vol)))
        @test hdr.dim == vol.header.dim
        @test hdr.scl_slope == 1 && hdr.scl_inter == 0 # the scaling is in the data
    end
    a, _ = loadmag(fn_int16; rescale=true)
    @test all(Float32.(readmag(fn_int16; rescale=true)) .== reshape(a, size(a)[1:4]))
    a, _ = loadphase(fn_int16; fix_ge=true)
    @test all(Float32.(readphase(fn_int16; fix_ge=true)) .== reshape(a, size(a)[1:4]))
    @test loadheader(fn_phase).dim == readphase(fn_phase).header.dim

    # the writer produces the bytes NIfTI.jl produces
    vol = readphase(fn_phase)
    hdr = header(vol)
    img = Float32.(vol)[:,:,:,1]
    tmp = mktempdir()
    for name in ("a.nii", "a.nii.gz")
        savenii(img, name, tmp, hdr)
        niwrite(joinpath(tmp, "b" * name[2:end]), NIVolume(hdr, img))
        @test read(joinpath(tmp, name)) == read(joinpath(tmp, "b" * name[2:end]))
        name == "a.nii" && @test read(joinpath(tmp, name))[353:end] == reinterpret(UInt8, vec(img))
        @test niread(joinpath(tmp, name)) == img
    end
    savenii(img .> 100, "mask", tmp, hdr)
    m, _ = loadnii(joinpath(tmp, "mask.nii"))
    @test eltype(niread(joinpath(tmp, "mask.nii")).raw) == UInt8
    @test all((m .!= 0)[:,:,:,1,1] .== (img .> 100))
    # the binary datatype, one bit per voxel, as older versions wrote masks
    savenii(img .> 100, "bits", tmp, hdr; datatype=Bool)
    @test eltype(niread(joinpath(tmp, "bits.nii")).raw) == Bool
    savenii(img .> 100, "bits_noheader", tmp; datatype=Bool)
    @test eltype(niread(joinpath(tmp, "bits_noheader.nii")).raw) == Bool
    b, _ = loadnii(joinpath(tmp, "bits.nii"))
    @test b[:,:,:,1,1] == Float32.(img .> 100)
    # a slope of 0 means unscaled data, whatever the intercept
    hdr0 = copy(hdr); hdr0.scl_slope = 0; hdr0.scl_inter = 5
    MriResearchTools._niwrite(joinpath(tmp, "slope0.nii"), hdr0, img)
    @test first(loadnii(joinpath(tmp, "slope0.nii")))[:,:,:,1,1] == Float32.(niread(joinpath(tmp, "slope0.nii")))
    savenii(round.(img .* 100), "int16", tmp, hdr; datatype=Int16)
    @test eltype(niread(joinpath(tmp, "int16.nii")).raw) == Int16
    @test_throws ArgumentError savenii(img, "conflict", tmp, hdr; voxel_size=(1, 1, 1))

    # a big endian file reads the same
    bytes = read(fn_phase)
    be = copy(bytes)
    io = IOBuffer(); write(io, NIfTI.byteswap(copy(vol.header)))
    be[1:348] .= take!(io)
    be[353:end] .= reinterpret(UInt8, hton.(vec(collect(vol.raw))))
    write(joinpath(tmp, "be.nii"), be)
    a_be, hdr_be = loadphase(joinpath(tmp, "be.nii"))
    @test a_be == first(loadphase(fn_phase))
    @test hdr_be.dim == vol.header.dim
    @test all(Float32.(readphase(joinpath(tmp, "be.nii"))) .== reshape(a_be, size(vol)))
end

@testitem "NIfTI-2" begin
    using MriResearchTools.NIfTI
    fn = "data/small/int16.nii"
    vol = niread(fn)
    tmp = mktempdir()

    # the same data and header values in a NIfTI-2 file
    hdr2 = NIVolume(vol.raw; nifti2=true).header
    unused = (:data_type, :db_name, :extents, :session_error, :regular, :glmax, :glmin)
    for f in fieldnames(NIfTI.NIfTI1Header)
        f in (unused..., :sizeof_hdr, :magic, :vox_offset) && continue
        setproperty!(hdr2, f, getfield(vol.header, f))
    end
    vol2 = NIVolume(hdr2, vol.raw)
    niwrite(joinpath(tmp, "le.nii"), vol2)
    niwrite(joinpath(tmp, "le.nii.gz"), vol2)
    open(joinpath(tmp, "be.nii"), "w") do io
        write(io, NIfTI.byteswap(copy(vol2.header)), Int32(0), hton.(vol.raw))
    end

    for name in ("le.nii", "le.nii.gz", "be.nii"), load in (loadphase, loadmag, loadnii)
        a, hdr = load(joinpath(tmp, name))
        a1, hdr1 = load(fn)
        @test a == a1
        @test hdr isa NIfTI.NIfTI1Header
        @test all(getfield(hdr, f) == getfield(hdr1, f) for f in fieldnames(typeof(hdr)) if !(f in unused))
    end
    @test loadheader(joinpath(tmp, "le.nii")).dim == vol.header.dim
    hdr2.dim = (2, 40000, 1, 1, 1, 1, 1, 1)
    @test_throws ArgumentError MriResearchTools._nifti1(hdr2)

    # extensions before the data, also with padding or big endian, and .hdr/.img pairs
    raw = vol.raw
    swap(x, big) = big ? hton(x) : x
    expected = first(loadnii(fn))
    for hdr in (vol.header, vol2.header), big in (false, true), pad in (0, 16), pair in (false, true), offset in (0, 16)
        h = copy(hdr)
        v2 = h isa NIfTI.NIfTI2Header
        v2 && (h.dim = vol.header.dim)
        h.magic = pair ? (v2 ? NIfTI.NI2_MAGIC : NIfTI.NI1_MAGIC) : (v2 ? NIfTI.NP2_MAGIC : NIfTI.NP1_MAGIC)
        ext = 32 + pad
        h.vox_offset = pair ? offset : h.sizeof_hdr + 4 + ext
        data_file = joinpath(tmp, pair ? "e.img" : "e.nii")
        open(joinpath(tmp, pair ? "e.hdr" : "e.nii"), "w") do io
            write(io, big ? NIfTI.byteswap(copy(h)) : h, UInt8[1, 0, 0, 0])
            write(io, swap(Int32(32), big), swap(Int32(6), big), zeros(UInt8, 24 + pad))
        end
        open(data_file, pair ? "w" : "a") do io
            write(io, zeros(UInt8, pair ? offset : 0), swap.(raw, big))
        end
        @test first(loadnii(joinpath(tmp, pair ? "e.hdr" : "e.nii"))) == expected
    end

    # fix_ge does not depend on the stored type: phase with a jump of half a period in every second slice
    smooth = [0.2x + 0.1y - 1 for x in 1:6, y in 1:5, z in 1:4]
    jump = [iseven(z) ? pi : 0 for x in 1:6, y in 1:5, z in 1:4]
    for (T, lo, hi) in ((Int16, -4096, 4095), (Int16, -30000, 29994), (Int8, -120, 120), (UInt16, 0, 65535), (UInt8, 0, 250), (Float32, -pi, pi))
        stored = lo .+ (rem2pi.(smooth .+ jump, RoundNearest) .+ pi) ./ 2pi .* (hi - lo)
        stored[1], stored[2] = lo, hi # the full range
        file = joinpath(tmp, "ge.nii")
        niwrite(file, NIVolume(T <: Integer ? round.(T, stored) : T.(stored)))
        step = T <: Integer ? 2pi / (hi - lo) : 1e-5
        for fixed in (Float32.(readphase(file; fix_ge=true)), loadphase(file; fix_ge=true)[1][:,:,:,1,1])
            # the fixed phase is inverted
            difference = rem2pi.(-fixed .- smooth, RoundNearest)
            offset = difference[3,1,1]
            @test all(abs.(rem2pi.(difference[3:end,:,:] .- offset, RoundNearest)) .<= 3step)
        end
    end

    # readphase keeps the NIfTI-2 header, and savenii writes it
    phase = readphase(joinpath(tmp, "le.nii"))
    @test header(phase) isa NIfTI.NIfTI2Header
    savenii(phase, "out", tmp, header(phase))
    out = niread(joinpath(tmp, "out.nii"))
    @test out.header isa NIfTI.NIfTI2Header
    @test out == Float32.(phase)
    # a volume with a scaling, without a header
    savenii(phase, joinpath(tmp, "out.nii"))
    @test niread(joinpath(tmp, "out.nii")) == Float32.(phase)

    # an image that does not fit in a header leaves an existing file as it is
    before = read(joinpath(tmp, "out.nii"))
    @test_throws InexactError savenii(zeros(Float32, 40000), joinpath(tmp, "out.nii"); header=vol.header)
    @test read(joinpath(tmp, "out.nii")) == before
end
