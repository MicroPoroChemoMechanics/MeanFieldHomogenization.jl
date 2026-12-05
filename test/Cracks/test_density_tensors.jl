using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
import Symbolics

# =============================================================================
#  test_density_tensors.jl — the crack density tensors α, β and the dilute
#  compliance of circular cracks they give. The reference is the sum of the
#  compliance contributions of the families, computed by the COD route.
# =============================================================================

const CANON_DT = TensND.CanonicalBasis{3, Float64}()
canon(t) = components(TensND.express(t, CANON_DT))

# Three non-coaxial families of circular cracks.
families_dt() = [
    (0.06, PennyCrack(1.0; euler_angles = (0.0, 0.0))),
    (0.05, PennyCrack(1.0; euler_angles = (π / 4, 0.0))),
    (0.04, PennyCrack(1.0; euler_angles = (π / 3, π / 5))),
]

@testset "α and β: definitions and the dilute compliance" begin
    fam = families_dt()
    α, β = crack_density_tensors(fam)
    n(c) = collect(canon(crack_normal(c)))
    @test canon(α) ≈ sum(ε * n(c) * n(c)' for (ε, c) in fam)
    @test tr(canon(α)) ≈ sum(first, fam)
    B = canon(β)
    @test B[1, 2, 3, 3] ≈ sum(ε * n(c)[1] * n(c)[2] * n(c)[3]^2 for (ε, c) in fam)
    @test B[1, 2, 3, 3] ≈ B[3, 1, 3, 2]                        # fully symmetric
    C₀ = TensISO{3}(3 * 30.0, 2 * 18.0)
    ΔS = dilute_crack_compliance(α, β, C₀)
    ref = sum(delta_inverse_property(c, inverse_property_contribution(c, C₀), ε) for (ε, c) in fam)
    @test canon(ΔS) ≈ canon(ref) rtol = 1.0e-12
end

@testset "random orientations: the isotropic moments" begin
    # The twelve vertices of an icosahedron, six directions: a spherical design
    # of degree five, so the second and fourth moments are those of the sphere.
    φ = (1 + √5) / 2
    dirs = [[0, 1, φ], [0, -1, φ], [1, φ, 0], [-1, φ, 0], [φ, 0, 1], [φ, 0, -1]]
    angles(d) = (u = normalize(d); (acos(u[3]), atan(u[2], u[1])))
    ε = 0.3
    α, β = crack_density_tensors([(ε / 6, PennyCrack(1.0; euler_angles = angles(d))) for d in dirs])
    @test canon(α) ≈ (ε / 3) * I(3)
    @test canon(β) ≈ canon(ε * (tens_J4(3, Float64) / 3 + 2 * tens_K4(3, Float64) / 15)) atol = 1.0e-14
end

@testset "a cell, derivatives and symbols" begin
    C_s = TensISO{3}(3 * 30.0, 2 * 18.0)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
    for (k, (ε, c)) in enumerate(families_dt())
        add_phase!(rve, Symbol(:F, k), c, Dict(:C => C_s); density = ε)
    end
    @test canon(crack_density_tensors(rve).α) ≈ canon(crack_density_tensors(families_dt()).α)
    # The dilute compliance is that of the stress-driven dilute scheme.
    @test canon(inv(homogenize(rve, DiluteDual(:M)))) ≈
        canon(inv(C_s) + dilute_crack_compliance(crack_density_tensors(rve)..., C_s)) rtol = 1.0e-12
    # Linear in the densities, through a dual number.
    dα = ForwardDiff.derivative(x -> canon(crack_density_tensors([(x, PennyCrack(1.0))]).α), 0.2)
    @test dα ≈ [0 0 0; 0 0 0; 0 0 1]
    # Symbolic densities and moduli.
    Symbolics.@variables ε E ν
    αs, βs = crack_density_tensors([(ε, PennyCrack(1.0))])
    ΔS = dilute_crack_compliance(αs, βs, TensISO{3}(E / (1 - 2ν), E / (1 + ν)))
    S3333 = Symbolics.simplify(canon(ΔS)[3, 3, 3, 3])
    @test Symbolics.isequal(Symbolics.simplify(S3333 - 16 * ε * (1 - ν^2) / (3E)), 0)
end
