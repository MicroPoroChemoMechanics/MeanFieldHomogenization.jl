using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using StaticArrays
using Random

# =============================================================================
#  Nested spheres of different centers, elasticity.
#
#  References: the layered sphere when the centers coincide, springs and
#  membranes included; Eshelby's sphere when the layers have the same stiffness,
#  wherever the inner spheres sit; the conditions of perfect and spring
#  interfaces checked point by point on the displacement and the traction
#  evaluated directly from their series, which no addition theorem enters; the
#  major symmetry of the contribution tensor and its behavior under a change of
#  frame.
# =============================================================================

_exe_C(k, μ) = TensISO{3}(3k, 2μ)
_exe_mandel(t) = mandel(t, CanonicalBasis{3, Float64}())
_exe_index(n, m) = n * (n + 1) + m + 1                                    # the harmonic (n, m)
_exe_solution(j, n, m) = n == 0 ? 1 : 1 + 3 * (_exe_index(n, m) - 2) + j  # the solution (j, n, m)
_exe_norm(n, m) = sqrt(factorial(big(n - m)) * factorial(big(n + m)))

const _EXE_C0 = _exe_C(1.0, 0.6)
const _EXE_RADII = (0.3, 0.6, 1.0)
const _EXE_CENTERS = ((0.05, -0.1, 0.15), (0.02, 0.1, -0.05), (0.0, 0.0, 0.0))
const _EXE_KMU = ((5.0, 2.0), (2.0, 1.5), (0.8, 0.3))

@testset "excentered sphere, elasticity — equal centers: the layered sphere" begin
    C₁, C₂ = _exe_C(5.0, 2.0), _exe_C(2.0, 1.5)
    perfect = PerfectInterface{Float64}()
    for itf in (
            (perfect, perfect), (SpringInterface(3.0, 2.0), perfect), (perfect, SpringInterface(4.0, 1.0)),
            (MembraneInterface(0.7, 0.4), MembraneInterface(0.2, 0.5)),
        )
        ball = LayeredSphere((0.5, 1.0), (C₁, C₂); interfaces = itf)
        s = ExcenteredSphere((0.5, 1.0), ((0.2, 0.1, -0.3), (0.2, 0.1, -0.3)), (C₁, C₂); interfaces = itf)
        for f in (gradient_gradient_concentration, flux_gradient_concentration, property_contribution)
            @test _exe_mandel(f(s, C₁, _EXE_C0; nmax = 3)) ≈ _exe_mandel(f(ball, C₁, _EXE_C0)) rtol = 1.0e-12
        end
    end
end

@testset "excentered sphere, elasticity — one stiffness: Eshelby's sphere" begin
    C₁ = _exe_C(5.0, 2.0)
    s = ExcenteredSphere(_EXE_RADII, _EXE_CENTERS, (C₁, C₁, C₁))
    for f in (gradient_gradient_concentration, flux_gradient_concentration, property_contribution)
        @test _exe_mandel(f(s, C₁, _EXE_C0)) ≈ _exe_mandel(f(Sphere(), C₁, _EXE_C0)) rtol = 1.0e-12
    end
    rve(geom) = (
        r = RVE(); add_phase!(r, :m, Sphere(), Dict(:C => _EXE_C0); fraction = :rest);
        add_phase!(r, :p, geom, Dict(:C => C₁); fraction = 0.3); r
    )
    @test _exe_mandel(homogenize(rve(s), MoriTanaka(), :C)) ≈ _exe_mandel(homogenize(rve(Sphere()), MoriTanaka(), :C)) rtol = 1.0e-11
end

# Largest defects of the interface conditions over points drawn on each of the
# three interfaces, the fields being evaluated from their series truncated at `nmax`:
# the jump of the traction, and the displacement jump minus what the interface
# law makes of the traction (nothing through a perfect interface, 𝐒·t through a
# spring). A remote strain of generic direction, of unit order.
function _exe_interface_defects(nmax)
    itfs = (SpringInterface(3.0, 2.0), PerfectInterface{Float64}(), SpringInterface(5.0, 1.5))
    s = ExcenteredSphere(_EXE_RADII, _EXE_CENTERS, map(x -> _exe_C(x...), _EXE_KMU); interfaces = itfs)
    κ₀, μ₀ = k_mu(_EXE_C0)
    moduli(k) = k ≤ 3 ? _EXE_KMU[k] : (κ₀, μ₀)
    poisson(k) = ((κ, μ) = moduli(k); (3κ - 2μ) / (2 * (3κ + μ)))
    center(k) = SVector(_EXE_CENTERS[k])
    E = SMatrix{3, 3}(0.3, 0.1, -0.2, 0.1, -0.5, 0.4, -0.2, 0.4, 0.8)
    ν₀, R = poisson(4), _EXE_RADII[3]
    # E·x on the regular solutions about the outer center, scaled on its sphere
    remote = zeros(ComplexF64, 1 + 3 * ((nmax + 1)^2 - 1))
    e(j, n, m, v) = (remote[_exe_solution(j, n, m)] = v * R^(n - 2 + j) / _exe_norm(n, m))
    e(3, 0, 0, tr(E) / (4ν₀ - 2))
    e(1, 2, 0, (2E[3, 3] - E[1, 1] - E[2, 2]) / 3)
    e₁, e₂ = E[1, 3] - im * E[2, 3], E[1, 1] - E[2, 2] - 2im * E[1, 2]
    e(1, 2, 1, e₁); e(1, 2, -1, -conj(e₁)); e(1, 2, 2, e₂); e(1, 2, -2, conj(e₂))
    sol = excentered_elasticity_solve(s, _EXE_C0, remote; nmax)
    families(n, regular) = n == 0 ? (regular ? (3,) : (1,)) : (1, 2, 3)
    # the displacement of layer k (4: the matrix) from its series
    function displacement(k, x)
        ν = poisson(k)
        u = zeros(Complex{eltype(x)}, 3)
        xr = x - center(min(k, 3))
        y = regular_solid_harmonics(xr, nmax + 1)
        coef, r = k ≤ 3 ? (sol.regular[k], _EXE_RADII[k]) : (remote, R)
        for n in 0:nmax, m in (-n):n, j in families(n, true)
            u += coef[_exe_solution(j, n, m)] * (_exe_norm(n, m) / r^(n - 2 + j)) * regular_lame_solution(j, n, m, xr, ν, y)
        end
        if k > 1
            xi = x - center(k - 1)
            Y = irregular_solid_harmonics(xi, nmax + 1)
            r = _EXE_RADII[k - 1]
            for n in 0:nmax, m in (-n):n, i in families(n, false)
                u += sol.irregular[k - 1][_exe_solution(i, n, m)] * (r^(n + 3 - i) / _exe_norm(n, m)) * irregular_lame_solution(i, n, m, xi, ν, Y)
            end
        end
        return real.(u)
    end
    function traction(k, x, n)
        κ, μ = moduli(k)
        G = ForwardDiff.jacobian(z -> displacement(k, z), x)
        ε = (G + G') / 2
        return (κ - 2μ / 3) * tr(ε) * n + 2μ * (ε * n)
    end
    far = SVector(40.0, -25.0, 30.0)
    remote_defect = norm(displacement(4, far) - E * far) / norm(E * far)
    rng = Random.Xoshiro(2)
    traction_defect, law_defect = zeros(3), zeros(3)
    for k in 1:3, _ in 1:6
        n = normalize(@SVector randn(rng, 3))
        x = center(k) + _EXE_RADII[k] * n
        t⁻, t⁺ = traction(k, x, n), traction(k + 1, x, n)
        jump = displacement(k + 1, x) - displacement(k, x)
        sₙ, sₜ = itfs[k] isa SpringInterface ? spring_compliances(itfs[k]) : (0.0, 0.0)
        tₙ = (t⁻ ⋅ n) * n
        traction_defect[k] = max(traction_defect[k], norm(t⁺ - t⁻))
        law_defect[k] = max(law_defect[k], norm(jump - sₙ * tₙ - sₜ * (t⁻ - tₙ)))
    end
    return (; traction_defect, law_defect, remote_defect)
end

@testset "excentered sphere, elasticity — the interface conditions, point by point" begin
    coarse, fine = _exe_interface_defects(6), _exe_interface_defects(14)
    # the remote strain is recovered far away
    @test fine.remote_defect ≤ 1.0e-4
    # The conditions hold up to the truncation, which decreases geometrically on
    # every interface. It does so slowly on the second one: the first sphere is
    # 0.07 away from it, and a decaying series converges slowly point by point
    # that close to its center, although the averages converge fast.
    @test all(fine.traction_defect .≤ coarse.traction_defect ./ 10)
    @test all(fine.law_defect .≤ coarse.law_defect ./ 10)
    @test fine.traction_defect[1] ≤ 1.0e-5 && fine.traction_defect[3] ≤ 1.0e-5
    @test all(≤(1.0e-4), fine.law_defect)
end

@testset "excentered sphere, elasticity — convergence, symmetry, change of frame" begin
    particle(centers) = ExcenteredSphere(
        (0.5, 1.0), centers, (_exe_C(5.0, 2.0), _exe_C(2.0, 1.5));
        interfaces = (SpringInterface(3.0, 2.0), MembraneInterface(0.2, 0.5))
    )
    offset = SVector(0.12, -0.2, 0.3)
    s = particle((Tuple(offset), (0.0, 0.0, 0.0)))
    A, N = excentered_strain_and_polarization(s, _EXE_C0; nmax = 12)
    @test norm(N - transpose(N)) ≤ 1.0e-12 * norm(N)                      # reciprocity, not imposed
    A₈, N₈ = excentered_strain_and_polarization(s, _EXE_C0; nmax = 8)
    @test norm(N₈ - N) ≤ 1.0e-6 * norm(N)
    @test norm(A₈ - A) ≤ 1.0e-6 * norm(A)
    N₄ = last(excentered_strain_and_polarization(s, _EXE_C0; nmax = 4))
    @test norm(N₄ - N) > norm(N₈ - N)
    # the eccentricity matters
    N₀ = last(excentered_strain_and_polarization(particle(((0.0, 0.0, 0.0), (0.0, 0.0, 0.0))), _EXE_C0; nmax = 4))
    @test norm(N - N₀) > 1.0e-3 * norm(N)
    # a translation of the particle changes nothing, a rotation turns its tensors
    shift = SVector(0.7, -1.1, 0.4)
    @test last(excentered_strain_and_polarization(particle((Tuple(offset + shift), Tuple(shift))), _EXE_C0; nmax = 8)) ≈ N₈ rtol = 1.0e-11
    Q = SMatrix{3, 3}(TensND.rotation_matrix(0.4, 1.1, -0.7))
    tensor = property_contribution(s, _EXE_C0, _EXE_C0)
    rotated = property_contribution(particle((Tuple(Q * offset), (0.0, 0.0, 0.0))), _EXE_C0, _EXE_C0)
    # the same components, in the basis that turns with the particle
    turned = Tens(Array(canonical_components(tensor)), Basis(Matrix(Q)))
    @test _exe_mandel(rotated) ≈ _exe_mandel(turned) rtol = 1.0e-10
    # the three tensors a scheme reads
    𝔸, ℕ = gradient_gradient_concentration(s, _EXE_C0, _EXE_C0), property_contribution(s, _EXE_C0, _EXE_C0)
    @test _exe_mandel(𝔸) ≈ A₈ rtol = 1.0e-13
    @test _exe_mandel(flux_gradient_concentration(s, _EXE_C0, _EXE_C0)) ≈ _exe_mandel(ℕ + _EXE_C0 ⊡ 𝔸) rtol = 1.0e-13
end

@testset "excentered sphere, elasticity — derivatives and extended precision" begin
    # one stiffness: Eshelby's sphere, differentiated with respect to the shear modulus
    homogeneous(μ) = _exe_mandel(
        flux_gradient_concentration(ExcenteredSphere(_EXE_RADII, _EXE_CENTERS, ntuple(_ -> _exe_C(5.0, μ), 3)), _exe_C(5.0, μ), _EXE_C0; nmax = 4)
    )[4, 4]
    eshelby(μ) = _exe_mandel(flux_gradient_concentration(Sphere(), _exe_C(5.0, μ), _EXE_C0))[4, 4]
    @test ForwardDiff.derivative(homogeneous, 2.0) ≈ ForwardDiff.derivative(eshelby, 2.0) rtol = 1.0e-11
    # the position of the core and the stiffness of its spring, against a centered difference
    function n33(z, kₙ)
        s = ExcenteredSphere(
            (0.4, 1.0), ((0.1, 0.0, z), (0.0, 0.0, 0.0)), (_exe_C(5.0, 2.0), _exe_C(2.0, 1.5));
            interfaces = (SpringInterface(kₙ, 2.0), PerfectInterface{Float64}())
        )
        return last(excentered_strain_and_polarization(s, _EXE_C0; nmax = 6))[3, 3]
    end
    h = 1.0e-5
    @test ForwardDiff.derivative(z -> n33(z, 3.0), 0.25) ≈ (n33(0.25 + h, 3.0) - n33(0.25 - h, 3.0)) / 2h rtol = 1.0e-6
    @test ForwardDiff.derivative(k -> n33(0.25, k), 3.0) ≈ (n33(0.25, 3.0 + h) - n33(0.25, 3.0 - h)) / 2h rtol = 1.0e-6
    setprecision(BigFloat, 256) do
        C₁, C₀ = _exe_C(big(5.0), big(2.0)), _exe_C(big(1.0), big(6) / 10)
        s = ExcenteredSphere(big.(_EXE_RADII), map(x -> big.(x), _EXE_CENTERS), (C₁, C₁, C₁))
        N = mandel(property_contribution(s, C₁, C₀; nmax = 3), CanonicalBasis{3, BigFloat}())
        ref = mandel(property_contribution(Sphere(big(1.0)), C₁, C₀), CanonicalBasis{3, BigFloat}())
        @test eltype(N) === BigFloat
        @test norm(N - ref) ≤ 1.0e-60 * norm(ref)
    end
end

@testset "excentered sphere, elasticity — what is refused" begin
    C = _exe_C(5.0, 2.0)
    s = ExcenteredSphere((0.5, 1.0), ((0.0, 0.0, 0.1), (0.0, 0.0, 0.0)), (C, C))
    @test_throws ArgumentError excentered_strain_and_polarization(s, _EXE_C0; nmax = 1)
    @test_throws DimensionMismatch excentered_elasticity_solve(s, _EXE_C0, zeros(ComplexF64, 5); nmax = 3)
end
