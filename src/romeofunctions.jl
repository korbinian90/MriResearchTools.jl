const romeo = unwrap # access unwrap function via alias romeo
const romeo! = unwrap!

"""
    calculateB0_unwrapped(unwrapped_phase, mag, TEs)

Calculates B0 in [Hz] from unwrapped phase.
TEs in [ms].
The phase offsets have to be removed prior.

See also [`mcpc3ds`](@ref)
"""
calculateB0_unwrapped(unwrapped_phase, mag, TEs) = calculateB0_unwrapped(unwrapped_phase, mag, TEs, Val(:phase_snr))
Base.@constprop :aggressive calculateB0_unwrapped(unwrapped_phase, mag, TEs, type::Symbol) = calculateB0_unwrapped(unwrapped_phase, mag, TEs, Val(type))
# with the weighting as a Val every array type is static, which compiled programs need
function calculateB0_unwrapped(unwrapped_phase, mag, TEs, type::Val)
    num, den = _sum_echoes((phase, TE) -> phase / TE, unwrapped_phase, mag, TEs, type)
    B0 = _drop_echo_dim((1000 / 2π) .* num ./ den)
    B0[.!isfinite.(B0)] .= 0
    return B0
end

# drops the summed echo dimension 4, keeping a channel dimension 5
_drop_echo_dim(B0::AbstractArray{<:Any,N}) where N = reshape(B0, ntuple(i -> size(B0, i < 4 ? i : i + 1), Val(N - 1)))

get_B0_snr(mag, TEs) = get_B0_snr(mag, TEs, Val(:phase_snr))
Base.@constprop :aggressive get_B0_snr(mag, TEs, type::Symbol) = get_B0_snr(mag, TEs, Val(type))
function get_B0_snr(mag, TEs, type::Val)
    num, den = _sum_echoes((m, TE) -> m, mag, mag, TEs, type)
    return num ./ den
end

function _B0_weight(mag, TE, ::Val{type}) where type
    type == :phase_snr && return mag * TE
    type == :phase_var && return mag * mag * TE * TE
    type == :average && return 1.0
    type == :TEs && return TE
    type == :mag && return mag
    type == :simulated_mag && return exp(-TE / 20) * TE
    error("The phase weighting option '$type' is not defined!")
end

# The sums over the echoes (dimension 4) of f(value, TE) * weight and of the weight.
# One loop instead of broadcasts, which take more memory and compile to much more code.
function _sum_echoes(f::F, values, mag, TEs, type::Val{T}) where {F,T}
    TEs = to_dim(TEs, Val(4))
    values, mag = _as_array(values), _as_array(mag)
    if !(T in (:phase_snr, :phase_var, :mag))
        mag = TEs # not used
    end
    v, m, TE = oneunit(eltype(values)), oneunit(eltype(mag)), oneunit(eltype(TEs))
    weight = _B0_weight(m, TE, type)
    ax = Broadcast.combine_axes(values, mag, TEs)
    sum_ax = ntuple(i -> i == 4 ? Base.OneTo(1) : ax[i], Val(length(ax)))
    # add_sum widens small integers, as sum does
    term = f(v, TE) * weight
    num = fill!(similar(Array{typeof(Base.add_sum(term, term))}, sum_ax), 0)
    den = fill!(similar(Array{typeof(Base.add_sum(weight, weight))}, sum_ax), 0)
    for I in CartesianIndices(ax)
        J = CartesianIndex(ntuple(i -> i == 4 ? 1 : I[i], Val(length(ax))))
        TE = @inbounds TEs[1, 1, 1, _echo(TEs, I)]
        weight = _B0_weight(_at(mag, I), TE, type)
        @inbounds num[J] += f(_at(values, I), TE) * weight
        @inbounds den[J] += weight
    end
    return num, den
end

_as_array(a) = a
_as_array(a::Number) = fill(a)
_echo(TEs, I) = size(TEs, 4) == 1 ? 1 : I[4]
# a dimension of size 1 is the same for all indices, as in a broadcast
_at(a::AbstractArray{<:Any,N}, I) where N = @inbounds a[CartesianIndex(ntuple(i -> size(a, i) == 1 ? firstindex(a, i) : I[i], Val(N)))]

const romeovoxelquality = voxelquality
