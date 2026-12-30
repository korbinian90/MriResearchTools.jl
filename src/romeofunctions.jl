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
    TEs = to_dim(TEs, Val(4))
    weight = _B0_weight(type)
    mag = _needs_mag(type) ? mag : 1
    # B0 = 1000/2π * Σ(phase/TE * weight) / Σ(weight), summed over the echoes
    weighted_sum = _sum_echoes((phase, m, TE) -> phase / TE * weight(m, TE), unwrapped_phase, mag, TEs)
    sum_of_weights = _sum_echoes(weight, mag, TEs)
    B0 = (1000 / 2π) .* weighted_sum ./ sum_of_weights
    B0[.!isfinite.(B0)] .= 0
    return _drop_echo_dim(B0)
end

get_B0_snr(mag, TEs) = get_B0_snr(mag, TEs, Val(:phase_snr))
Base.@constprop :aggressive get_B0_snr(mag, TEs, type::Symbol) = get_B0_snr(mag, TEs, Val(type))
function get_B0_snr(mag, TEs, type::Val)
    TEs = to_dim(TEs, Val(4))
    weight = _B0_weight(type)
    return _sum_echoes((m, TE) -> m * weight(m, TE), mag, TEs) ./ _sum_echoes(weight, mag, TEs)
end

# the weight of an echo from its magnitude and echo time
_B0_weight(::Val{:phase_snr}) = (mag, TE) -> mag * TE
_B0_weight(::Val{:phase_var}) = (mag, TE) -> mag * mag * TE * TE
_B0_weight(::Val{:average}) = (mag, TE) -> 1.0
_B0_weight(::Val{:TEs}) = (mag, TE) -> TE
_B0_weight(::Val{:mag}) = (mag, TE) -> mag
_B0_weight(::Val{:simulated_mag}) = (mag, TE) -> exp(-TE / 20) * TE
_B0_weight(::Val{type}) where type = error("The phase weighting option '$type' is not defined!")

_needs_mag(::Union{Val{:phase_snr}, Val{:phase_var}, Val{:mag}}) = true
_needs_mag(::Val) = false

# sum(f.(arrays...); dims=4) without storing the values of all echoes
function _sum_echoes(f::F, arrays::Vararg{Any,N}) where {F,N}
    values = Broadcast.instantiate(Broadcast.broadcasted(f, arrays...))
    T = Broadcast.combine_eltypes(f, values.args)
    isconcretetype(T) || return sum(Broadcast.materialize(values); dims=4)
    return sum(values; dims=4, init=sum(T[])) # the empty sum is the zero of the result type
end

# drops the summed echo dimension 4, keeping a channel dimension 5
_drop_echo_dim(B0::AbstractArray{<:Any,N}) where N = reshape(B0, ntuple(i -> size(B0, i < 4 ? i : i + 1), Val(N - 1)))

const romeovoxelquality = voxelquality
