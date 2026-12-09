using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using StaticArrays

# =============================================================================
#  Elastic confocal spheroid with membrane interfaces.
#
#  References: the surface divergence of the surface stress recomputed in
#  Cartesian coordinates from the displacement alone; the sphere with the same
#  membranes (`LayeredSphere`, closed form); the perfect interface as the
#  membrane without stiffness; the major symmetry of the contribution tensor,
#  which the average stress owes to the stress carried by the membranes.
# =============================================================================

const _MBS = MeanFieldHomogenization.LayeredSpheroids
_mbs_C(k, μ) = TensISO{3}(3k, 2μ)
_mbs_mandel(A) = mandel(A, CanonicalBasis{3, Float64}())
_mbs_asym(M) = norm(M - transpose(M)) / norm(M)

# Two confocal layers of outer aspect ratio ω, with a membrane on each interface.
_mbs_radii(ω; b₁ = 0.6) = ((sqrt(b₁^2 + ω^2 - 1), ω), (b₁, one(b₁)))
_mbs_membranes(κs, μs) = (MembraneInterface(κs, μs), MembraneInterface(2κs, μs / 2))
_mbs_spheroid(ω, κs, μs; b₁ = 0.6, moduli = (_mbs_C(5.0, 2.0), _mbs_C(2.0, 1.5))) =
    LayeredSpheroid(_mbs_radii(ω; b₁)..., moduli; interfaces = _mbs_membranes(κs, μs))

# The same operator from the displacement alone, on a prolate spheroid of
# focal distance c: the strain by a Cartesian gradient, the projector from the
# normal of the confocal family, the divergence by a second Cartesian gradient.
function _mbs_cartesian_divergence(mode, x₀, c, μ, ν, κs, μs)
    function chart(x)
        r₁, r₂ = norm(x + SVector(0, 0, c)), norm(x - SVector(0, 0, c))
        return atan(x[2], x[1]), (r₁ - r₂) / 2c, (r₁ + r₂) / 2c
    end
    function frame(x)
        ϕ, p, q = chart(x)
        T = typeof(q)
        e = _MBS._cartesian_in_chart(ϕ, p, q, T)
        return ϕ, p, q, SMatrix{3, 3, T}(e[1]..., e[2]..., e[3]...)'
    end
    function u(x)
        ϕ, p, q, R = frame(x)
        return R * SVector(_MBS.mode_fields(mode, ϕ, p, q, c, μ, ν, typeof(q))[1])
    end
    function σs(x)
        n = frame(x)[4][:, 3]
        P = I - n * n'
        G = ForwardDiff.jacobian(u, x)
        ε = P * (G + G') / 2 * P
        return 2μs * ε + (κs - μs) * tr(ε) * P
    end
    n = frame(x₀)[4][:, 3]
    P = I - n * n'
    J = reshape(ForwardDiff.jacobian(x -> vec(σs(x)), x₀), 3, 3, 3)   # ∂ₖ σᵢⱼ
    d = SVector(ntuple(i -> sum(J[i, j, k] * P[j, k] for j in 1:3, k in 1:3), 3))
    return transpose(frame(x₀)[4]) * d                                   # (φ, p, q)
end

@testset "membrane spheroid — the surface divergence, against Cartesian coordinates" begin
    c, μ, ν, κs, μs = 1.3, 0.8, 0.27, 0.7, 0.4
    ϕ, p, q = 0.37, 0.41, 1.6
    x₀ = c * SVector(sqrt(1 - p^2) * sqrt(q^2 - 1) * cos(ϕ), sqrt(1 - p^2) * sqrt(q^2 - 1) * sin(ϕ), p * q)
    itf = MembraneInterface(κs, μs)
    for (pot, reg, n, m, trig) in ((0, :regular, 2, 0, :cos), (3, :irregular, 3, 0, :cos), (1, :regular, 3, 1, :cos), (2, :irregular, 2, 1, :sin), (3, :regular, 4, 2, :sin))
        g = _MBS.ModeGroup(pot, m, trig, n:n)
        d = _MBS._membrane_traction(g, reg, n, ϕ, p, q, c, μ, ν, itf, Float64)
        ref = _mbs_cartesian_divergence(_MBS.PNMode(pot, reg, n, m, trig), x₀, c, μ, ν, κs, μs)
        @test collect(d) ≈ ref rtol = 1.0e-9
    end
end

@testset "membrane spheroid — limits" begin
    C₀ = _mbs_C(1.0, 0.6)
    C₁, C₂ = _mbs_C(5.0, 2.0), _mbs_C(2.0, 1.5)
    # no stiffness: the perfect interface, to the last bit
    for ω in (3.0, 0.9)
        free = _mbs_spheroid(ω, 0.0, 0.0)
        perfect = LayeredSpheroid(_mbs_radii(ω)..., (C₁, C₂))
        for f in (gradient_gradient_concentration, flux_gradient_concentration)
            @test _mbs_mandel(f(free, C₁, C₀; D = 6)) == _mbs_mandel(f(perfect, C₁, C₀; D = 6))
        end
    end
    # a nearly spherical spheroid against the sphere with the same membranes:
    # the gap is of the order of the eccentricity, on the strain and on the stress
    for ε in (1.0e-2, 2.0e-3)
        s = _mbs_spheroid(1 + ε, 0.7, 0.4)
        axis, disk = _mbs_radii(1 + ε)
        ball = LayeredSphere(cbrt.(axis .* disk .^ 2), (C₁, C₂); interfaces = _mbs_membranes(0.7, 0.4))
        for f in (gradient_gradient_concentration, flux_gradient_concentration)
            ref = _mbs_mandel(f(ball, C₁, C₀))
            @test norm(_mbs_mandel(f(s, C₁, C₀)) - ref) ≤ ε * norm(ref)
        end
    end
end

@testset "membrane spheroid — convergence and symmetry" begin
    C₀ = _mbs_C(1.0, 0.6)
    for (ω, b₁) in ((3.0, 0.6), (1 / 3, 0.97))
        s = _mbs_spheroid(ω, 0.7, 0.4; b₁)
        N = _mbs_mandel(property_contribution(s, s.moduli[1], C₀))
        # the exact contribution is major-symmetric; the truncation shows as asymmetry
        @test _mbs_asym(N) ≤ 2.0e-5
        N8 = _mbs_mandel(property_contribution(s, s.moduli[1], C₀; D = 8))
        @test norm(N8 - N) ≤ 2.0e-3 * norm(N)
        @test _mbs_asym(N8) > _mbs_asym(N)
        # the stress the membranes carry is part of the average stress
        r = _MBS.spheroid_layer_strain_concentration(s, C₀)
        @test norm(_mbs_mandel(r.surface)) > 1.0e-2 * norm(N)
        @test _mbs_asym(N - _mbs_mandel(r.surface)) > 100 * _mbs_asym(N)
    end
end

@testset "membrane spheroid — derivatives" begin
    C₀ = _mbs_C(1.0, 0.6)
    b(κs) = _mbs_mandel(flux_gradient_concentration(_mbs_spheroid(3.0, κs, 0.4), _mbs_C(5.0, 2.0), C₀; D = 8))
    h = 1.0e-5
    @test ForwardDiff.derivative(b, 0.7) ≈ (b(0.7 + h) - b(0.7 - h)) / 2h rtol = 1.0e-6
    # nested, the surface moduli and a layer modulus together
    g(x) = sum(
        _mbs_mandel(
            flux_gradient_concentration(
                _mbs_spheroid(3.0, x[1], x[2]; moduli = (_mbs_C(x[3], 2.0), _mbs_C(2.0, 1.5))), _mbs_C(x[3], 2.0), C₀; D = 6
            )
        )
    )
    x₀ = [0.7, 0.4, 5.0]
    H = ForwardDiff.hessian(g, x₀)
    @test H ≈ transpose(H) rtol = 1.0e-10
    k = 1.0e-4
    e₁ = [1.0, 0.0, 0.0]
    @test H[:, 1] ≈ (ForwardDiff.gradient(g, x₀ + k * e₁) - ForwardDiff.gradient(g, x₀ - k * e₁)) / 2k rtol = 1.0e-5
end
