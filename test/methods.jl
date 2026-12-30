@testitem "methods" begin
# Data
fn_phase = "data/small/Phase.nii"
fn_mag = "data/small/Mag.nii"
phase_nii = readphase(fn_phase)
mag_nii = readmag(fn_mag)
I = mag_nii .* exp.(1im .* phase_nii)
TEs = 4:4:12

# homodyne
h1 = homodyne(mag_nii, phase_nii)
h2 = homodyne(Float32.(mag_nii), Float32.(phase_nii))
h3 = homodyne(I)
h4 = homodyne(mag_nii, phase_nii; sigma=[5,5])
h5 = homodyne(mag_nii, phase_nii; dims=1:3)

@test h1 == h2
@test h1 == h3
@test h1 != h4
@test h1 != h5
@test h4 != h5

# inplace test
I2 = copy(I)
@test I == I2
homodyne!(I2)
@test I != I2
@test h3 == I2

# calculateB0
unwrapped = romeo(phase_nii; TEs=TEs)
B0 = calculateB0_unwrapped(unwrapped, mag_nii, TEs)
@test all(isfinite.(B0))
B0 = calculateB0_unwrapped(unwrapped, mag_nii, TEs, :phase_snr)
@test all(isfinite.(B0))
B0 = calculateB0_unwrapped(unwrapped, mag_nii, TEs, :average)
@test all(isfinite.(B0))
B0 = calculateB0_unwrapped(unwrapped, mag_nii, TEs, :TEs)
@test all(isfinite.(B0))
B0 = calculateB0_unwrapped(unwrapped, mag_nii, TEs, :mag)
@test all(isfinite.(B0))
B0 = calculateB0_unwrapped(unwrapped, mag_nii, TEs, :simulated_mag)
@test all(isfinite.(B0))
# a channel dimension is kept: (x, y, z, echo, channel) gives (x, y, z, channel)
mag = Float32.(mag_nii)
B05 = calculateB0_unwrapped(cat(unwrapped, unwrapped; dims=5), cat(mag, mag; dims=5), TEs)
@test size(B05) == (size(unwrapped)[1:3]..., 2)
@test B05[:,:,:,2] == calculateB0_unwrapped(unwrapped, mag, TEs)
max_abs(x) = maximum(abs, filter(!isnan, x); init=0.0)
same(x, y) = size(x) == size(y) && isnan.(x) == isnan.(y) && max_abs(x - y) <= 1e-6max_abs(y)
# the same values as the formula, also for integer echo times and one magnitude value per echo
for te in (TEs, Float64.(TEs), Float32.(TEs) .+ 0.1f0), m in (mag, rand(Float32, 1, 1, 1, length(TEs)), fill(Int16(15000), size(mag)), mag .> 100)
    te4 = reshape(te, 1, 1, 1, :)
    weights = (phase_snr=m .* te4, phase_var=m .* m .* te4 .* te4, average=ones(size(te4)), TEs=te4, mag=m, simulated_mag=exp.(-te4 / 20) .* te4)
    for (type, w) in pairs(weights)
        expected = (1000 / 2π) * sum(unwrapped ./ te4 .* w; dims=4) ./ sum(w; dims=4)
        expected[.!isfinite.(expected)] .= 0
        B0 = calculateB0_unwrapped(unwrapped, m, te, type)
        @test same(B0, expected[:,:,:,1])
        @test eltype(B0) == eltype(expected)
        snr, expected_snr = get_B0_snr(m, te, type), sum(m .* w; dims=4) ./ sum(w; dims=4)
        @test same(snr, expected_snr)
        @test eltype(snr) == eltype(expected_snr)
    end
end
@test calculateB0_unwrapped(unwrapped, 2, TEs, :mag) ≈ calculateB0_unwrapped(unwrapped, mag, TEs, :average) rtol=1e-6
# the magnitude is not used by these weightings
for type in (:average, :TEs, :simulated_mag), m in (nothing, Float32[])
    @test calculateB0_unwrapped(unwrapped, m, TEs, type) == calculateB0_unwrapped(unwrapped, mag, TEs, type)
end
@test calculateB0_unwrapped(unwrapped, mag, Any[TEs...]) ≈ calculateB0_unwrapped(unwrapped, mag, TEs)
# one magnitude for all echoes weights them equally
@test calculateB0_unwrapped(unwrapped, mag[:,:,:,1] .+ 1, TEs, :mag) ≈ calculateB0_unwrapped(unwrapped, mag, TEs, :average) rtol=1e-6
@test size(get_B0_snr(mag[:,:,:,1], 4, :mag)) == (size(mag)[1:3]..., 1)
snr = get_B0_snr(mag_nii, TEs)
@test all(isfinite.(snr))
m = "The phase weighting option 'magTEs' is not defined!"
@test_throws ErrorException(m) B0 = calculateB0_unwrapped(unwrapped, mag_nii, TEs, :magTEs)

# make border of image noise
phase = Float32.(phase_nii)
phase[1:3,:,:,:] .= 2π .* rand.() .- π
phase[(end-2):end,:,:,:] .= 2π .* rand.() .- π
phase[:,1:3,:,:] .= 2π .* rand.() .- π
phase[:,(end-2):end,:,:] .= 2π .* rand.() .- π
phase[:,:,1:3,:] .= 2π .* rand.() .- π
phase[:,:,(end-2):end,:] .= 2π .* rand.() .- π

# getvoxelquality
vq = romeovoxelquality(phase; TEs=TEs)
@test all(isfinite.(vq))
@test size(vq) == size(phase_nii)[1:3]

# mask_from_voxelquality
mask = mask_from_voxelquality(vq; threshold=0.5)
@test mask isa AbstractArray{<:Bool}
@test !all(mask .== true)
@test !all(mask .== false)

bm = brain_mask(mask)
@test bm isa AbstractArray{<:Bool}
@test !all(bm .== true)
@test !all(bm .== false)


# NumART2star
t2s_true = 30.0
decay(TEs) = reshape(exp.(-TEs ./ t2s_true), 1, 1, 1, :)
TEs_eq = 4:4:20
m = decay(TEs_eq)
old = (TEs_eq[end]-TEs_eq[1]) / 2(length(TEs_eq)-1) * (m[1]+m[end]+2sum(m[2:end-1])) / (m[1]-m[end])
@test NumART2star(m, TEs_eq)[1] ≈ old
TEs_uneq = [4, 5, 7, 12, 20]
m = decay(TEs_uneq)
trapz = sum(diff(TEs_uneq) .* (m[1:end-1] .+ m[2:end]) ./ 2)
@test NumART2star(m, TEs_uneq)[1] ≈ trapz / (m[1]-m[end])
@test abs(NumART2star(decay(4:0.1:20), 4:0.1:20)[1] - t2s_true) < 0.01

end
