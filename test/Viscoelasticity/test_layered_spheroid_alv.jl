using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
import QuadGK

# =============================================================================
#  test_layered_spheroid_alv.jl — the confocal layered spheroid in aging linear
#  viscoelasticity.
#
#  The references are independent of the code under test: the elastic
#  spheroid for constant kernels, and the Eshelby route of an aging
#  homogeneous spheroid (`hill_kernel`, `dilute_concentration_alv`) for one
#  layer, or for a core whose coating is the matrix itself.
# =============================================================================

const LSA = MeanFieldHomogenization.LayeredSpheroids
const VA = MeanFieldHomogenization.Viscoelasticity

# An aging isotropic relaxation law: each modulus relaxes towards a long-term
# value with a characteristic time that grows with the age t'.
aging_law(k0, k1, τk, m0, m1, τm) = VA.ViscoLaw(
    (t, tp) -> TensISO{3}(
        3 * (k0 + k1 * exp(-(t - tp) / (τk + tp / 2))), 2 * (m0 + m1 * exp(-(t - tp) / (τm + tp)))
    )
)

@testset "elastic blocks: displacement affine, traction (1-2ν)-quadratic in ν" begin
    # What the aging solver rests on: sampling the elastic blocks at three ν
    # identifies them exactly, checked at a fourth value.
    s = LSA.LayeredSpheroid((1.0, 1.3), (0.6, sqrt(1.69 - 0.64)), (TensISO{3}(9.0, 2.0), TensISO{3}(15.0, 4.0)))
    xg, wg = QuadGK.gauss(36)
    tdegs = collect(0:9)
    nt = length(tdegs)
    for case in (LSA.AxisymmetricCase(), LSA.TransverseShearCase(:cos), LSA.LongitudinalShearCase(:sin))
        groups = LSA._case_groups(case, 4)
        M(ν) = first(LSA._elastic_block(groups, (:regular, :irregular), s.q[1], s.c, 0.5, ν, 0.37, xg, wg, tdegs, Float64))
        coef = VA._region_coefficients(groups, (:regular, :irregular), s.q[1], s.c, 0.37, xg, wg, tdegs, Float64)
        ν = 0.37
        du, tr = 1:(3nt), (3nt + 1):(6nt)
        disp = coef.disp[1] + ν * coef.disp[2] + ν^2 * coef.disp[3]
        trac = (coef.trac[1] + ν * coef.trac[2] + ν^2 * coef.trac[3]) / (1 - 2ν)
        @test disp ≈ M(ν)[du, :] atol = 1.0e-13 * maximum(abs, M(ν))
        @test trac ≈ M(ν)[tr, :] atol = 1.0e-13 * maximum(abs, M(ν))
        @test maximum(abs, coef.disp[3]) ≤ 1.0e-13 * maximum(abs, coef.disp[1])   # affine
    end
end

@testset "constant kernels: the elastic spheroid at every instant" begin
    C1, C2, C0 = TensISO{3}(9.0, 2.0), TensISO{3}(15.0, 4.0), TensISO{3}(6.0, 1.4)
    s = LSA.LayeredSpheroid((1.0, 1.3), (0.6, sqrt(1.69 - 0.64)), (C1, C2))
    times = [0.0, 1.0, 2.5]
    n = length(times)
    law0 = heaviside_law(C0)
    A = gradient_gradient_concentration_alv(s, law0, times)
    @test A ≈ kron(Matrix(1.0I, n, n), TensND.mandel(LSA.spheroid_strain_concentration(s, C0).A)) atol = 1.0e-13
    lay = LSA.spheroid_layer_strain_concentration(s, C0)
    Nel = sum(LSA.layer_volume_fraction(s, k) * TensND.mandel((LSA.layer_modulus(s, k) - C0) ⊡ lay.layers[k]) for k in 1:2)
    @test property_contribution_alv(s, law0, times) ≈ kron(Matrix(1.0I, n, n), Nel) atol = 1.0e-12
end

@testset "one aging layer: the Eshelby route, prolate and oblate" begin
    lawM, lawI = aging_law(2.0, 1.5, 1.0, 0.7, 0.6, 0.8), aging_law(4.0, 2.0, 0.5, 1.5, 1.2, 2.0)
    times = collect(range(0.0, 4.0; length = 7))
    C0 = VA._trapezoidal_relaxation(lawM, times, 6)
    CE = VA._trapezoidal_relaxation(lawI, times, 6)
    for (a, b) in ((1.0, 0.6), (0.6, 1.0))
        A = gradient_gradient_concentration_alv(LSA.LayeredSpheroid((a,), (b,), (lawI,)), lawM, times)
        Aref = dilute_concentration_alv(CE, C0, hill_kernel(Ellipsoid(b, b, a), lawM, times))
        @test A ≈ Aref atol = 1.0e-12
    end
end

@testset "a coating equal to the matrix, the layers, and Mori–Tanaka" begin
    lawM, lawI = aging_law(2.0, 1.5, 1.0, 0.7, 0.6, 0.8), aging_law(4.0, 2.0, 0.5, 1.5, 1.2, 2.0)
    times = collect(range(0.0, 4.0; length = 6))
    s = LSA.LayeredSpheroid((1.0, 1.3), (0.6, sqrt(1.69 - 0.64)), (lawI, lawM))
    A₁ = gradient_gradient_concentration_alv(s, lawM, times; layer = 1)
    A₂ = gradient_gradient_concentration_alv(s, lawM, times; layer = 2)
    C0, CE = VA._trapezoidal_relaxation(lawM, times, 6), VA._trapezoidal_relaxation(lawI, times, 6)
    @test A₁ ≈ dilute_concentration_alv(CE, C0, hill_kernel(Ellipsoid(0.6, 0.6, 1.0), lawM, times)) atol = 1.0e-12
    f₁ = LSA.layer_volume_fraction(s, 1)
    @test gradient_gradient_concentration_alv(s, lawM, times) ≈ f₁ * A₁ + (1 - f₁) * A₂ atol = 1.0e-12
    # A shell of matrix contributes nothing: the contribution is the core's.
    N_core = dilute_contribution_alv(CE, C0, hill_kernel(Ellipsoid(0.6, 0.6, 1.0), lawM, times))
    @test property_contribution_alv(s, lawM, times) ≈ f₁ * N_core atol = 1.0e-11
    @test_throws ArgumentError gradient_gradient_concentration_alv(s, lawM, times; layer = 3)

    function cell(geom)
        rve = RVE()
        add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => lawM); fraction = :rest)
        add_phase!(rve, :I, geom, Dict(:C => lawI); fraction = 0.2)
        return rve
    end
    for scheme in (Dilute(), MoriTanaka(), Voigt())
        C_s = homogenize_alv(cell(LSA.LayeredSpheroid((1.0,), (0.6,), (lawI,))), scheme, :C; times)
        C_e = homogenize_alv(cell(Ellipsoid(0.6, 0.6, 1.0)), scheme, :C; times)
        @test Matrix(C_s) ≈ Matrix(C_e) atol = 1.0e-11
    end
end

@testset "derivative with respect to a parameter of the inclusion" begin
    lawM = aging_law(2.0, 1.5, 1.0, 0.7, 0.6, 0.8)
    times = collect(range(0.0, 3.0; length = 5))
    C0 = VA._trapezoidal_relaxation(lawM, times, 6)
    P = hill_kernel(Ellipsoid(0.6, 0.6, 1.0), lawM, times)
    by_spheroid(x) = gradient_gradient_concentration_alv(
        LSA.LayeredSpheroid((1.0,), (0.6,), (aging_law(x, 2.0, 0.5, 1.5, 1.2, 2.0),)), lawM, times
    )
    by_eshelby(x) = dilute_concentration_alv(VA._trapezoidal_relaxation(aging_law(x, 2.0, 0.5, 1.5, 1.2, 2.0), times, 6), C0, P)
    @test ForwardDiff.derivative(by_spheroid, 4.0) ≈ ForwardDiff.derivative(by_eshelby, 4.0) atol = 1.0e-12
end

@testset "laws that do not age: the correspondence principle" begin
    # Laplace–Carson transforms of k(t) = k₀ + k₁ e^{-t/τ}: k*(p) = k₀ + k₁ p/(p + 1/τ).
    nonaging(k₀, k₁, τk, m₀, m₁, τm) = (
        VA.ViscoLaw((t, tp) -> TensISO{3}(3 * (k₀ + k₁ * exp(-(t - tp) / τk)), 2 * (m₀ + m₁ * exp(-(t - tp) / τm)))),
        p -> TensISO{3}(3 * (k₀ + k₁ * p / (p + 1 / τk)), 2 * (m₀ + m₁ * p / (p + 1 / τm))),
    )
    (lawM, cM), (law1, c1), (law2, c2) =
        nonaging(2.0, 1.5, 1.0, 0.7, 0.6, 0.8), nonaging(4.0, 2.0, 0.5, 1.5, 1.2, 2.0), nonaging(1.0, 0.5, 2.0, 0.4, 0.8, 0.3)
    b₂ = sqrt(1.69 - 0.64)
    Astar(p) = Matrix(TensND.mandel(LSA.spheroid_strain_concentration(LSA.LayeredSpheroid((1.0, 1.3), (0.6, b₂), (c1(p), c2(p))), cM(p)).A))
    checked = [1.0, 4.0]
    A_lc = [inverse_carson(Astar, t, GaverStehfest(16)) for t in checked]
    function gap(n)
        grid = collect(range(0.0, 4.0; length = n))
        A = gradient_gradient_concentration_alv(LSA.LayeredSpheroid((1.0, 1.3), (0.6, b₂), (law1, law2)), lawM, grid)
        step = A * kron(ones(n), Matrix(1.0I, 6, 6))
        return maximum(maximum(abs, step[(6i - 5):(6i), :] - l) for (i, l) in zip((findfirst(≈(t), grid) for t in checked), A_lc))
    end
    g₁, g₂ = gap(17), gap(33)
    @test g₂ < 2.0e-3
    @test 3.5 < g₁ / g₂ < 4.5          # the order two of the trapezoidal rule
end

@testset "what the aging spheroid refuses" begin
    lawM, lawI = aging_law(2.0, 1.5, 1.0, 0.7, 0.6, 0.8), aging_law(4.0, 2.0, 0.5, 1.5, 1.2, 2.0)
    times = [0.0, 1.0]
    spring = LSA.LayeredSpheroid((1.0,), (0.6,), (lawI,); interfaces = (SpringInterface(1.0, 1.0),))
    @test_throws ArgumentError gradient_gradient_concentration_alv(spring, lawM, times)
    tilted = LSA.LayeredSpheroid((1.0,), (0.6,), (lawI,); axis = (1.0, 0.0, 0.0))
    @test_throws ArgumentError gradient_gradient_concentration_alv(tilted, lawM, times)
    conductor = heaviside_law(TensISO{3}(2.0))
    s = LSA.LayeredSpheroid((1.0,), (0.6,), (lawI,))
    @test_throws ArgumentError gradient_gradient_concentration_alv(s, conductor, times)
    @test_throws ArgumentError property_contribution_alv(s, conductor, times)
end
