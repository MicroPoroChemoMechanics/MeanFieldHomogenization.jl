using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
import ForwardDiff


@testset "conductive crack — closed form and limits" begin
    a, k₀, C = 1.0, 1.0e-3, 2.0e-2
    cr = ConductiveCrack(a; conductivity = C)
    @test fracture_conductivity(cr) == C
    # Its geometry is the wrapped penny's.
    @test semi_major(cr) == semi_minor(cr) == a
    @test aspect_ratio(cr) == 1

    # 𝕂 = γ/(1 + πγ/(4k₀)) (δ − n̂⊗n̂),  γ = C/2a
    γ = C / (2a)
    κ = γ / (1 + π * γ / (4k₀))
    K = TensND.canonical_components(property_contribution(cr, TensISO{3}(k₀)))
    @test K[1, 1] ≈ κ rtol = 1.0e-12
    @test K[2, 2] ≈ κ rtol = 1.0e-12
    @test K[3, 3] ≈ 0.0 atol = 1.0e-18      # purely in-plane
    @test K[1, 2] ≈ 0.0 atol = 1.0e-18

    # Ideal fracture C → ∞ : 𝕂 → (4k₀/π)(δ − n̂⊗n̂)
    ideal = TensND.canonical_components(property_contribution(ConductiveCrack(a; conductivity = 1.0e8), TensISO{3}(k₀)))
    @test ideal[1, 1] ≈ 4k₀ / π rtol = 1.0e-6
end

@testset "conductive crack — against the spheroid limit" begin
    # The independent gate: the same quantity as the ω → 0 limit of the
    # package's own (untouched) highly-conductive spheroid contribution, with
    # k_f = C/(2aω) so that C stays finite.
    a, k₀, C = 1.0, 1.0e-3, 2.0e-2
    cr = ConductiveCrack(a; conductivity = C)
    closed = TensND.canonical_components(property_contribution(cr, TensISO{3}(k₀)))[1, 1]
    prev = Inf
    for ω in (1.0e-3, 1.0e-4, 1.0e-5)
        N = property_contribution(Ellipsoid(a, a, a * ω), TensISO{3}(C / (2a * ω)), TensISO{3}(k₀))
        err = abs(ω * TensND.canonical_components(N)[1, 1] - closed)
        @test err < prev                      # converging to the closed form
        prev = err
    end
    @test prev / closed < 1.0e-4
end

@testset "conductive crack — anisotropic reference" begin
    # No closed form there; the limit is taken numerically and Richardson
    # extrapolated. Check it against a much smaller ω computed directly.
    a, C = 1.0, 2.0e-2
    cr = ConductiveCrack(a; conductivity = C)
    Kani = Tens([1.0e-3 0.0 0.0; 0.0 2.0e-3 0.0; 0.0 0.0 4.0e-4])
    K = TensND.canonical_components(property_contribution(cr, Kani))
    ref = TensND.canonical_components(MeanFieldHomogenization.Cracks._flat_spheroid_limit(cr, Kani, 1.0e-6))
    @test K[1, 1] ≈ ref[1, 1] rtol = 1.0e-4
    @test K[2, 2] ≈ ref[2, 2] rtol = 1.0e-4
    @test abs(K[3, 3]) < 1.0e-3 * abs(K[1, 1])

    # An isotropic medium in generic storage must reproduce the closed form —
    # the two independent routes meeting.
    k₀ = 1.0e-3
    K_gen = TensND.canonical_components(MeanFieldHomogenization.Cracks._conductive_crack_K(cr, Tens(components(TensISO{3}(k₀)))))
    K_iso = TensND.canonical_components(property_contribution(cr, TensISO{3}(k₀)))
    @test K_gen[1, 1] ≈ K_iso[1, 1] rtol = 1.0e-7
end

@testset "conductive crack — elasticity is inherited" begin
    # A flowing crack is mechanically an ordinary open crack.
    C₀ = TensISO{3}(3 * 30.0, 2 * 18.0)
    plain = PennyCrack(1.0; euler_angles = (π / 4, 0.0))
    flow = ConductiveCrack(plain, 1.0e-3)
    @test TensND.canonical_components(cod_tensor(flow, C₀)) ≈ TensND.canonical_components(cod_tensor(plain, C₀)) rtol = 1.0e-14
    @test TensND.canonical_components(inverse_property_contribution(flow, C₀)) ≈ TensND.canonical_components(inverse_property_contribution(plain, C₀)) rtol = 1.0e-14
    @test MeanFieldHomogenization.Cracks.crack_density_factor(flow) ≈ 4π / 3
    # In the crack's number type, not rounded to Float64.
    @test MeanFieldHomogenization.Cracks.crack_density_factor(PennyCrack(big"1.0")) == 4 * big(π) / 3
    @test MeanFieldHomogenization.Cracks.crack_density_factor(RibbonCrack(big"1.0")) == big(π)
end

@testset "conductive crack — guards" begin
    @test_throws ArgumentError ConductiveCrack(EllipticCrack(2.0, 1.0), 1.0e-3)
    @test_throws ArgumentError ConductiveCrack(1.0; conductivity = -1.0)
    cr = ConductiveCrack(1.0; conductivity = 1.0e-3)
    @test fracture_conductivity(with_conductivity(cr, 5.0e-4)) == 5.0e-4
end

@testset "fracture_permeability" begin
    ks, a, C = 1.0e-6, 1.0, 1.0e-3
    cr = ConductiveCrack(a; conductivity = C)

    # No fractures: the matrix.
    @test TensND.canonical_components(fracture_permeability(ks, (cr,), (0.0,)))[1, 1] ≈ ks rtol = 1.0e-12

    # Dilute: one iteration of the additive condition.
    d = 1.0e-4
    γ = C / (2a); κ = γ / (1 + π * γ / (4ks))
    K = TensND.canonical_components(fracture_permeability(ks, (cr,), (d,)))
    @test K[1, 1] ≈ ks + (4π / 3) * d * κ rtol = 1.0e-3
    @test K[3, 3] ≈ ks rtol = 1.0e-9          # no gain normal to the fractures

    # Two vertical families (normals e₁ and e₂): e₃ lies in BOTH planes, so it
    # must conduct most.
    fams = (
        ConductiveCrack(a; conductivity = C, euler_angles = (π / 2, 0.0)),
        ConductiveCrack(a; conductivity = C, euler_angles = (π / 2, π / 2)),
    )
    A = TensND.canonical_components(fracture_permeability(ks, fams, (0.05, 0.05)))
    @test A[3, 3] > A[1, 1] > ks
    @test A[1, 1] ≈ A[2, 2] rtol = 1.0e-2     # symmetric pair

    # Monotone growth with density — the self-consistent estimate stiffens
    # sharply as the network connects.
    prev = ks
    for dd in (0.01, 0.05, 0.1)
        k33 = TensND.canonical_components(fracture_permeability(ks, fams, (dd, dd)))[3, 3]
        @test k33 > prev
        prev = k33
    end

    @test_throws ArgumentError fracture_permeability(ks, (cr,), (0.1, 0.2))
end

@testset "the estimate really is self-consistent" begin
    # THE regression test for the fixed point. A conductivity of 10⁻¹⁸ m² is
    # the physical setting (a tight rock), and it is exactly where a fixed
    # absolute tolerance silently turns the estimate into the DILUTE one: the
    # first iterate is already within 10⁻¹⁰ of the second, the loop exits, and
    # the answer comes out linear in `d` and independent of the fracture
    # conductivity. Both closed forms below discriminate the two.
    ks = 1.0e-18

    # Quasi-uniform orientations (Fibonacci sphere), so the family average is
    # the isotropic one, ⟨𝟏 − n̲⊗n̲⟩ = (2/3)𝟏.
    n = 96
    ϕ = π * (3 - sqrt(5.0))
    dirs = [(acos(1 - 2(k - 0.5) / n), ϕ * k) for k in 1:n]
    fams = Tuple(
        ConductiveCrack(1.0; conductivity = 1.0e-6, euler_angles = e) for e in dirs
    )

    # A flowing crack saturates at 4k₀/π in a reference of conductivity k₀, so
    # each family contributes (4π/3)dᵢ(4k₀/π)⟨𝟏 − n̲⊗n̲⟩ = (32/9)dᵢ k₀ 𝟏 and the
    # self-consistent condition K = k_s + (32/9) d K closes in closed form:
    #
    #     K/k_s = 1/(1 − 32d/9),   percolating at d_c = 9/32.
    #
    # The dilute estimate would give 1 + 32d/9 instead — the two part company
    # by a factor 3 already at d = 0.2.
    for dtot in (0.05, 0.15, 0.25)
        K = TensND.canonical_components(fracture_permeability(ks, fams, Tuple(fill(dtot / n, n)); maxiters = 5000))
        ratio = (K[1, 1] + K[2, 2] + K[3, 3]) / (3ks)
        @test ratio ≈ 1 / (1 - 32dtot / 9) rtol = 5.0e-3
        @test ratio > 1 + 32dtot / 9                 # NOT the dilute estimate
    end

    # Past the percolation threshold the estimate does not diverge: the
    # flowing-crack contribution saturates at the fracture conductivity itself,
    # so the network conducts at the γ = C/2a scale rather than the matrix one.
    two = (
        ConductiveCrack(1.0; conductivity = 6.7e-11, euler_angles = (π / 2, π / 8)),
        ConductiveCrack(1.0; conductivity = 6.7e-11, euler_angles = (π / 2, 7π / 8)),
    )
    below = TensND.canonical_components(fracture_permeability(ks, two, (0.05, 0.05)))
    above = TensND.canonical_components(fracture_permeability(ks, two, (0.37, 0.37); maxiters = 5000))
    @test below[2, 2] < 10ks                          # still a tight rock
    @test above[2, 2] > 1.0e5 * ks                    # …and a reservoir past it

    # Bounded above by the saturated contribution of every family, since
    # γ/(1 + πγ/4k₀) ≤ γ whatever the reference: with n̲ᵢ horizontal at 22.5°
    # and 157.5°, Σᵢ(𝟏 − n̲ᵢ⊗n̲ᵢ)₂₂ = 2 − 2sin²(22.5°).
    γ = 6.7e-11 / 2
    bound = ks + (4π / 3) * 0.37 * γ * (2 - 2 * sind(22.5)^2)
    @test above[2, 2] < bound
end

@testset "fracture_permeability from an RVE" begin
    ks, C₀ = 1.0e-6, TensISO{3}(3 * 30.0, 2 * 18.0)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C₀, :K => TensISO{3}(ks)); fraction = :rest)
    add_phase!(
        rve, :F, ConductiveCrack(1.0; conductivity = 1.0e-3),
        Dict(:C => C₀, :K => TensISO{3}(ks)); density = 0.05
    )
    K = TensND.canonical_components(fracture_permeability(rve))
    @test K[1, 1] > ks
    @test K[3, 3] ≈ ks rtol = 1.0e-6

    rve_plain = RVE()
    add_phase!(rve_plain, :M, Ellipsoid(1.0), Dict(:C => C₀, :K => TensISO{3}(ks)); fraction = :rest)
    add_phase!(rve_plain, :F, PennyCrack(1.0), Dict(:C => C₀, :K => TensISO{3}(ks)); density = 0.05)
    @test_throws ArgumentError fracture_permeability(rve_plain)
end

@testset "a fracture conductivity that carries a derivative" begin
    K₀ = TensISO{3}(1.0e-3)
    k(c) = TensND.canonical_components(property_contribution(ConductiveCrack(1.0; conductivity = c, euler_angles = (0.4, 0.9)), K₀))
    c₀, h = 2.0e-2, 1.0e-6
    dk = ForwardDiff.derivative(k, c₀)
    @test all(isfinite, dk) && maximum(abs, dk) > 0
    # Independent reference of the derivative: a centered difference.
    @test dk ≈ (k(c₀ + h) - k(c₀ - h)) / 2h rtol = 1.0e-7
    crack = ConductiveCrack(1.0; conductivity = ForwardDiff.Dual(c₀, 1.0))
    @test fracture_conductivity(crack) isa ForwardDiff.Dual
    @test semi_major(crack) === 1.0                       # the geometry keeps its type
end

@testset "conductive cracks in the schemes: the limit of a flat conducting spheroid" begin
    # A family of density d and fracture conductivity C is the limit ω → 0 of
    # spheroids of aspect ratio ω, of conductivity C/(2aω) and of volume fraction
    # (4π/3) d ω: every scheme is compared with its own estimate on those
    # spheroids, extrapolated in ω, in a cell that also holds an inclusion.
    K₀, K₁ = TensISO{3}(1.0e-3), TensISO{3}(5.0e-3)
    C, d, angles = 2.0e-2, 0.1, (0.4, 0.9)
    cc = TensND.canonical_components
    function cell(family!; distribution = nothing, open_density = 0.0)
        rve = distribution === nothing ? RVE() : RVE(; distribution_shape = distribution)
        add_phase!(rve, :M, Ellipsoid(1.0), Dict(:K => K₀); fraction = :rest)
        add_phase!(rve, :I, Ellipsoid(1.0), Dict(:K => K₁); fraction = 0.15)
        family!(rve)
        open_density > 0 && add_phase!(rve, :O, PennyCrack(1.0; euler_angles = (1.1, 0.2)), Dict(:K => K₀); density = open_density)
        return rve
    end
    crack!(rve) = add_phase!(rve, :F, ConductiveCrack(1.0; conductivity = C, euler_angles = angles), Dict(:K => K₀); density = d)
    flat!(ω) = rve -> add_phase!(
        rve, :F, Ellipsoid(1.0, 1.0, ω; euler_angles = angles), Dict(:K => TensISO{3}(C / 2ω)); fraction = 4π / 3 * d * ω
    )
    limit(scheme; kw...) = (10 * cc(homogenize(cell(flat!(1.0e-5); kw...), scheme, :K)) - cc(homogenize(cell(flat!(1.0e-4); kw...), scheme, :K))) / 9
    for (scheme, distribution) in (
            (Dilute(), nothing), (DiluteDual(), nothing), (MoriTanaka(), nothing), (SelfConsistent(), nothing),
            (AsymmetricSelfConsistent(), nothing), (AsymmetricSelfConsistent(; formulation = :compliance), nothing),
            (DifferentialScheme(), nothing), (Maxwell(), Ellipsoid(1.0)), (PonteCastanedaWillis(), Ellipsoid(1.0)),
        )
        K = homogenize(cell(crack!; distribution), scheme, :K)
        @test cc(K) ≈ limit(scheme; distribution) rtol = 1.0e-6
        # The family conducts in its plane: the estimate is above the one without it.
        K_without = homogenize(cell(identity; distribution), scheme, :K)
        @test minimum(eigvals(Symmetric(reshape(cc(K) - cc(K_without), 3, 3)))) > -1.0e-12
    end
    # Randomly oriented families: the orientation average of the contribution.
    random!(rve) = add_phase!(rve, :F, ConductiveCrack(1.0; conductivity = C), Dict(:K => K₀); density = d, symmetrize = :iso)
    random_flat!(ω) = rve -> add_phase!(
        rve, :F, Ellipsoid(1.0, 1.0, ω), Dict(:K => TensISO{3}(C / 2ω)); fraction = 4π / 3 * d * ω, symmetrize = :iso
    )
    for scheme in (MoriTanaka(), SelfConsistent())
        K = homogenize(cell(random!), scheme, :K)
        K_flat(ω) = cc(homogenize(cell(random_flat!(ω)), scheme, :K))
        @test cc(K) ≈ (10 * K_flat(1.0e-5) - K_flat(1.0e-4)) / 9 rtol = 1.0e-6
        @test cc(K) ≈ cc(K)[1, 1] * Matrix(1.0I, 3, 3) atol = 1.0e-15
    end
    # Next to an open (insulating) family, which enters through its resistivity.
    for scheme in (MoriTanaka(), SelfConsistent(), AsymmetricSelfConsistent())
        @test cc(homogenize(cell(crack!; open_density = 0.2), scheme, :K)) ≈ limit(scheme; open_density = 0.2) rtol = 1.0e-6
    end

    # Concentration tensors: the family carries a flux and no gradient, and the
    # other phases have the concentrations of the flat spheroid limit.
    for (scheme, distribution) in (
            (Dilute(), nothing), (MoriTanaka(), nothing), (SelfConsistent(), nothing), (AsymmetricSelfConsistent(), nothing),
            (DifferentialScheme(), nothing), (DifferentialScheme(; formulation = :compliance), nothing), (Maxwell(), Ellipsoid(1.0)),
        )
        ct = concentration_tensors(cell(crack!; distribution, open_density = 0.05), scheme, :K)
        ct_flat = concentration_tensors(cell(flat!(1.0e-6); distribution, open_density = 0.05), scheme, :K)
        @test iszero(cc(ct.strain[:F]))
        for name in (:M, :I, :O)
            @test cc(ct.strain[name]) ≈ cc(ct_flat.strain[name]) rtol = 1.0e-4
            @test cc(ct.stress[name]) ≈ cc(ct_flat.stress[name]) rtol = 1.0e-4 atol = 1.0e-18
        end
        # Flux of the family: weight × concentration, the weights being d and (4π/3) d ω.
        @test d * cc(ct.stress[:F]) ≈ 4π / 3 * d * 1.0e-6 * cc(ct_flat.stress[:F]) rtol = 1.0e-4
        weighted(tensors) = sum(ct.weights[n] * cc(tensors[n]) for n in ct.names)
        @test weighted(ct.strain) ≈ Matrix(1.0I, 3, 3) rtol = 1.0e-9
        # The estimate is the major-symmetric part of the average flux (families
        # of different frames, Mori-Tanaka and asymmetric self-consistent).
        @test (weighted(ct.stress) + transpose(weighted(ct.stress))) / 2 ≈ cc(ct.effective) rtol = 1.0e-6
    end

    # The asymmetric self-consistent scheme on a matrix and its families is the
    # condition `fracture_permeability` solves.
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:K => K₀); fraction = :rest)
    crack!(rve)
    family = ConductiveCrack(1.0; conductivity = C, euler_angles = angles)
    K_fp = fracture_permeability(K₀, (family,), (d,); reltol = 1.0e-13)
    @test cc(homogenize(rve, AsymmetricSelfConsistent(), :K; reltol = 1.0e-13)) ≈ cc(K_fp) rtol = 1.0e-9
    # Alone in a matrix, the family adds nothing to the average gradient: the
    # Mori-Tanaka estimate is the dilute one.
    @test cc(homogenize(rve, MoriTanaka(), :K)) ≈ cc(homogenize(rve, Dilute(), :K)) rtol = 1.0e-14

    # Derivative along the fracture conductivity through the fixed point.
    k(c) = cc(homogenize(cell(r -> add_phase!(r, :F, ConductiveCrack(1.0; conductivity = c, euler_angles = angles), Dict(:K => K₀); density = d)), SelfConsistent(), :K; reltol = 1.0e-13))
    h = 1.0e-6
    @test ForwardDiff.derivative(k, C) ≈ (k(C + h) - k(C - h)) / 2h rtol = 1.0e-6

    # The resistivity contribution is the one of the dilute corrections, and the
    # crack has no opening scalar in conduction.
    R, N = MeanFieldHomogenization.Core.inverse_and_property_contribution(family, K₀)
    @test cc(N) == cc(property_contribution(family, K₀))
    @test cc(R) ≈ -cc(N) / 1.0e-3^2 rtol = 1.0e-14
    @test cc(inverse_property_contribution(family, K₀)) == cc(R)
    @test_throws "no opening tensor in conduction" cod_tensor(family, K₀)
    # In elasticity it is the wrapped crack.
    C₀ = TensISO{3}(3 * 20.0, 2 * 12.0)
    @test cc(cod_tensor(family, C₀)) == cc(cod_tensor(family.crack, C₀))
end
