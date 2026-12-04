using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using SymPyPythonCall   # top level on purpose: `@syms` below is expanded before any
# `using` nested in a @testset body would have run.

# =============================================================================
#  Concentration tensors for ellipsoids (dilute Eshelby).
# =============================================================================

@testset "gradient_gradient_concentration — iso sphere, iso matrix" begin
    # Analytical Eshelby for a sphere in iso matrix: A_εε is isotropic,
    # its two moduli are α = 1/(1 + 3k₀ₚ·Δk) and β similar for shear.
    # We cross-check the diagonal (1,1,1,1) entry and identity limit.
    E₀, ν₀ = 200.0, 0.3
    k₀ = E₀ / (3 * (1 - 2ν₀))
    μ₀ = E₀ / (2 * (1 + ν₀))
    C₀ = TensISO{3}(3k₀, 2μ₀)

    ell = Ellipsoid(1.0)

    # C₁ = C₀ → A = 𝕀
    A₀ = gradient_gradient_concentration(ell, C₀, C₀)
    @test A₀[1, 1, 1, 1] ≈ 1.0 rtol = 1.0e-12
    @test A₀[1, 2, 1, 2] ≈ 0.5 rtol = 1.0e-12

    # Stiffer inclusion: A_εε[1,1,1,1] < 1
    C₁ = TensISO{3}(3k₀ * 2, 2μ₀ * 2)
    A = gradient_gradient_concentration(ell, C₁, C₀)
    @test 0 < A[1, 1, 1, 1] < 1
end

@testset "4 concentration tensors are consistent" begin
    E₀, ν₀ = 1.0, 0.25
    k₀ = E₀ / (3 * (1 - 2ν₀))
    μ₀ = E₀ / (2 * (1 + ν₀))
    C₀ = TensISO{3}(3k₀, 2μ₀)
    C₁ = TensISO{3}(3k₀ * 1.8, 2μ₀ * 1.4)
    ell = Ellipsoid(1.0)

    A_εε = gradient_gradient_concentration(ell, C₁, C₀)
    A_σε = flux_gradient_concentration(ell, C₁, C₀)
    A_εσ = gradient_flux_concentration(ell, C₁, C₀)
    A_σσ = flux_flux_concentration(ell, C₁, C₀)

    # A_σε = C₁ : A_εε
    lhs = A_σε
    rhs = C₁ ⊡ A_εε
    @test lhs ≈ rhs rtol = 1.0e-10
    # A_εσ = A_εε : S₀
    S₀ = inv(C₀)
    rhs2 = A_εε ⊡ S₀
    @test A_εσ ≈ rhs2 rtol = 1.0e-10
    # A_σσ = C₁ : A_εε : S₀
    rhs3 = C₁ ⊡ A_εε ⊡ S₀
    @test A_σσ ≈ rhs3 rtol = 1.0e-10
end

@testset "gradient_gradient_concentration — triaxial ellipsoid, aniso stiffness" begin
    # Hand-picked triclinic stiffness (same reference as test_anisotropic.jl)
    ℬ = CanonicalBasis{3, Float64}()
    _KM_tri = [
        210.0 80.0 75.0 5.0 4.0 3.0;
        80.0 195.0 90.0 -2.0 3.0 -1.0;
        75.0 90.0 220.0 1.0 -2.0 2.0;
        5.0 -2.0 1.0 60.0 2.5 1.5;
        4.0 3.0 -2.0 2.5 65.0 -1.0;
        3.0 -1.0 2.0 1.5 -1.0 55.0
    ]
    C₀ = TensND.from_mandel(_KM_tri, ℬ)
    C₁ = 2.0 * C₀   # same symmetry, doubled
    ell = Ellipsoid(3.0, 2.0, 1.0)

    A = gradient_gradient_concentration(ell, C₁, C₀; method = :residues)
    A_nqg = gradient_gradient_concentration(ell, C₁, C₀; method = :nestedquadgk, reltol = 1.0e-12)
    @test maximum(abs, canonical_components(A - A_nqg)) < 1.0e-7 * maximum(abs, canonical_components(A))
end

@testset "Concentration — symbolic propagation (SymPy)" begin
    @syms k0 m0 kk1 mm1
    C₀ = TensISO{3}(3k0, 2m0)
    C₁ = TensISO{3}(3kk1, 2mm1)
    ell = Ellipsoid(1.0)
    A = gradient_gradient_concentration(ell, C₁, C₀)
    # Expression should be symbolic in k0, m0, kk1, mm1
    @test string(A[1, 1, 1, 1]) isa String    # smoke
    # A collapses to identity at C₁ = C₀
    A_id = gradient_gradient_concentration(ell, C₀, C₀)
    @test simplify(A_id[1, 1, 1, 1] - 1) == 0
end

@testset "Concentration — ForwardDiff.Dual" begin
    # Derivative of A_εε[3,3,3,3] w.r.t. Poisson's ratio of matrix
    ell = Ellipsoid(1.0)
    f = ν -> begin
        E = 1.0
        k = E / (3 * (1 - 2ν))
        μ = E / (2 * (1 + ν))
        C₀ = TensISO{3}(3k, 2μ)
        C₁ = 2.0 * C₀
        gradient_gradient_concentration(ell, C₁, C₀)[3, 3, 3, 3]
    end
    d = ForwardDiff.derivative(f, 0.3)
    # Finite-difference check
    ε = 1.0e-6
    fd = (f(0.3 + ε) - f(0.3 - ε)) / (2ε)
    @test d ≈ fd rtol = 1.0e-5
end

@testset "iterative schemes refuse SymPy moduli; the closed form of a TI coaxial spheroid" begin
    k, μ, f = SymPyPythonCall.symbols("k μ f", positive = true)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1, 1, 1), Dict(:C => TensISO{3}(3k, 2μ)); fraction = :rest)
    add_phase!(rve, :I, Ellipsoid(1, 1, 1), Dict(:C => TensISO{3}(6k, 4μ)); fraction = f)
    @test_throws "explicit scheme" homogenize(rve, SelfConsistent(), :C)
    @test_throws "explicit scheme" homogenize(rve, DifferentialScheme(), :C)
    # SymPy reaches the closed form by the type now, not through comparisons
    # that answer `false` when they cannot decide.
    Cti = ti_from_constants(k, μ, k / 3, 2k, μ / 2, [0, 0, 1])
    P = hill_tensor(Ellipsoid(1, 1, SymPyPythonCall.Sym(3) / 10), Cti)
    vals = (k => 5.0, μ => 2.0)
    num = [Float64(SymPyPythonCall.N(SymPyPythonCall.subs(x, vals...))) for x in components(P)]
    Cn = ti_from_constants(5.0, 2.0, 5.0 / 3, 10.0, 1.0, [0.0, 0.0, 1.0])
    @test num ≈ Array(components(hill_tensor(Ellipsoid(1.0, 1.0, 0.3), Cn))) rtol = 1.0e-12
end
