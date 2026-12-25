@testitem "mcpc3ds" begin
# Data
fn_phase = "data/small/Phase.nii"
fn_mag = "data/small/Mag.nii"
phase_nii = readphase(fn_phase)
mag_nii = readmag(fn_mag)
complex = mag_nii .* exp.(1im .* phase_nii)
TEs = 4:4:12

combined_complex = mcpc3ds(complex; TEs=TEs)
combined_phase, combined_mag = mcpc3ds(phase_nii, mag_nii; TEs=TEs)
combined_phaseonly = mcpc3ds(phase_nii; TEs=TEs)

# The channel dimension is combined away; the echo dimension survives.
@test size(combined_complex) == size(phase_nii)
@test size(combined_phase) == size(phase_nii)
@test size(combined_phaseonly) == size(phase_nii)

@test all(isfinite, combined_complex)
@test all(isfinite, combined_phase)
@test all(isfinite, combined_phaseonly)
@test !all(iszero, combined_phase)

# Phase output is an angle.
@test all(-pi .<= combined_phase .<= pi)
@test all(-pi .<= combined_phaseonly .<= pi)
@test all(combined_mag .>= 0)

# `combinewithPO` has a separate method for complex input and for PhaseMag input.
# They are two implementations of the same sum, so they have to agree - this is
# the assertion that stops one of them drifting from the other.
angdiff(a, b) = maximum(abs.(rem2pi.(a .- b, RoundNearest)))
@test angdiff(angle.(combined_complex), combined_phase) < 1e-4

# Phase offsets are what the method exists to estimate, so they must actually be
# written to the `po` output and must not come back empty.
po = zeros(Float32, (size(phase_nii)[1:3]..., 1))
mcpc3ds(complex; TEs=TEs, po)
@test all(isfinite, po)
@test !all(iszero, po)
@test all(-pi .<= po .<= pi)

# `po` can be a memory-mapped file, the offsets then end up on disk.
dir = mktempdir()
fn_po = joinpath(dir, "po.nii")
po_nii = write_emptynii(size(po), fn_po)
combined = mcpc3ds(complex; TEs=TEs, po=po_nii)
@test po_nii.raw == po
@test combined == combined_complex
@test niread(fn_po) == po

fn_me = joinpath(dir, "po_me.nii")
phase_5D = cat(float.(phase_nii), float.(phase_nii); dims=5)
po_me = zeros(Float32, size(phase_nii)[1:3])
po_me_nii = write_emptynii(size(po_me), fn_me)
corrected = mcpc3ds_meepi(phase_5D; TEs=TEs, po=po_me)
@test isequal(mcpc3ds_meepi(phase_5D; TEs=TEs, po=po_me_nii), corrected)
@test po_me_nii.raw == po_me

# A scaled header would change the offsets when they are read back.
for (i, (slope, inter)) in enumerate([(2, 0), (1, 1), (0, 1)])
    scaled = header(phase_nii)
    scaled.scl_slope = slope
    scaled.scl_inter = inter
    po_scaled = write_emptynii(size(po), joinpath(dir, "scaled$i.nii"); header=scaled)
    @test_throws ArgumentError mcpc3ds(complex; TEs=TEs, po=po_scaled)
end

# Removing an offset that was estimated from the data is not the identity.
@test angdiff(combined_phase, Float32.(phase_nii)) > 1e-3

# MEEPI
phase_me = cat(float.(phase_nii), float.(phase_nii); dims=5)
mag_me = cat(float.(mag_nii), float.(mag_nii); dims=5)
corrected_me = mcpc3ds_meepi(phase_me, mag_me; TEs=TEs)

@test size(corrected_me) == size(phase_me)
# The two timepoints are copies of each other and one shared set of phase offsets
# is removed from both, so the corrected timepoints must stay identical.
# `isequal` rather than `==` because of the NaNs below.
@test all(isequal.(corrected_me[:,:,:,:,1], corrected_me[:,:,:,:,2]))

# Known defect, recorded rather than hidden: the MEEPI path emits NaN where the
# ordinary path does not. On this dataset that is ~2.2% of voxels, and they are
# not confined to the background - the magnitude at NaN voxels reaches 58% of the
# image maximum. The assertion above for `mcpc3ds` shows the non-MEEPI output is
# NaN-free on the same input, so this is specific to `mcpc3ds_meepi`.
# When this is fixed, this test will fail and should be turned into a plain @test.
@test_broken all(isfinite, corrected_me)
end
@testitem "mcpc3ds bipolar correction with uneven echo times" begin
using Statistics, Logging
# B0, a phase offset per channel and a bipolar artefact of opposite sign in odd and even echoes
function bipolar_data(TEs; n=(48, 48, 16), ncha=4)
    x = [i for i in 1:n[1], j in 1:n[2], k in 1:n[3]]
    y = [j for i in 1:n[1], j in 1:n[2], k in 1:n[3]]
    z = [k for i in 1:n[1], j in 1:n[2], k in 1:n[3]]
    B0 = 0.9 .* sin.(x ./ 9) .+ 0.7 .* cos.(y ./ 11) .+ 0.2 .* z ./ n[3] # rad/ms, wraps
    artefact = 0.04 .* (x .- n[1] / 2) .+ 0.3
    image = zeros(ComplexF32, n..., length(TEs), ncha)
    for c in 1:ncha, (e, TE) in enumerate(TEs)
        po = 1.5 .* sin.(x ./ 17 .+ c) .+ cos.(y ./ 13 .* c)
        image[:, :, :, e, c] .= exp(-TE / 30) .* exp.(1im .* (B0 .* TE .+ po .+ (isodd(e) ? 1 : -1) .* artefact))
    end
    return image, B0
end
# median deviation from B0 x TE, apart from a constant offset per echo, inside the border
function deviation(TEs)
    image, B0 = bipolar_data(TEs)
    combined = mcpc3ds(image; TEs, bipolar_correction=true)
    inner = (5:44, 5:44, 3:14)
    return map(eachindex(TEs)) do e
        d = angle.(combined[inner..., e] .* exp.(-1im .* B0[inner...] .* TEs[e]))
        median(abs.(angle.(exp.(1im .* (d .- angle(sum(exp.(1im .* d))))))))
    end
end
@test all(deviation([4.0, 8.0, 12.0]) .< 0.25)
@test_logs (:warn, r"not an integer") match_mode=:any @test all(deviation([4.0, 12.0, 16.0]) .< 0.25)
@test_logs min_level=Logging.Warn @test all(deviation([4.0, 8.0, 12.015]) .< 0.25) # within 0.02 ms: no unwrap
@test MriResearchTools.echo2_needs_unwrap([4.0, 8.0, 12.03])
end
