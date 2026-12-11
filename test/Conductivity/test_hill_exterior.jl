using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using Random
import Symbolics

# =============================================================================
#  Second-order Hill tensor at a point, inside or outside an ellipsoid, in a
#  conductor: `hill_tensor(ell, K₀, x)`. Independent references: a direct
#  quadrature of the Green operator over the ellipsoid, the dipole field of a
#  ball (`_pair_ball_iso` with a receiver of zero radius), the jump −Γ(n) across
#  the boundary, the far field, the isotropic closed form against the
#  anisotropic one, and exact identities (harmonicity, gradient structure,
#  scaling, rotations).
# =============================================================================

const _HX_K = MeanFieldHomogenization

_hx_karr(t) = Array(TensND.canonical_components(t))
_hx_krel(A, B) = norm(A - B) / norm(B)
_hx_kdense(K) = TensND.Tens(_hx_karr(K))
# x = A·(ρ ŵ): a point of the ellipsoid homothetic to `ell` in the ratio ρ.
_hx_kpoint(ell, ŵ, ρ) = _hx_karr(_HX_K.Core.shape_tensor(ell) ⋅ TensND.Tens(ρ * normalize(ŵ)))
# Outward unit normal at the point x of the boundary: B⁻¹·x normalized, B = A·A.
function _hx_knormal(ell, x)
    A = _HX_K.Core.shape_tensor(ell)
    m = inv(A ⋅ A) ⋅ TensND.Tens(x)
    return m / norm(m)
end
_hx_kvolume(ell::Ellipsoid{3}) = 4π / 3 * prod(ell.semi_axes)
_hx_kvolume(ell::Ellipsoid{2}) = π * prod(ell.semi_axes)

# ∫_Ω G⁰(x − y) dV_y on the nodes of the interaction quadrature (Gauss–Legendre
# in radius and cos θ, trapezoid in azimuth); accurate for ρ ≥ 3.
_hx_kdirect(K₀, ell::Ellipsoid{3}, x; n = 24) = _hx_kdirect_sum(K₀, _HX_K.Interactions._region_nodes(ell, (n, n, 2n)), x)
_hx_kdirect(K₀, ell::Ellipsoid{2}, x; n = 40) = _hx_kdirect_sum(K₀, _HX_K.Interactions._region_nodes(ell, (n, 1, 2n)), x)
_hx_kdirect_sum(K₀, (pts, wts), x) =
    TensND.Tens(Array(sum(w * _HX_K.Core._green_operator(K₀, x - p) for (p, w) in zip(pts, wts))))

function _hx_krotation(rng, d)
    F = qr(randn(rng, d, d))
    Q = Matrix(F.Q) * Diagonal(sign.(diag(F.R)))
    det(Q) < 0 && (Q[:, 1] .*= -1)
    return Q
end

const _HX_KELL3 = Ellipsoid(3.0, 2.0, 1.0; euler_angles = (0.3, 0.7, -0.4))
const _HX_KELL2 = Ellipsoid(2.0, 0.7; angle = 0.4)
const _HX_KISO3 = TensISO{3}(2.5)
const _HX_KAN3 = TensND.Tens([3.0 0.4 -0.6; 0.4 2.0 0.3; -0.6 0.3 1.5])
const _HX_KISO2 = TensISO{2}(2.5)
const _HX_KAN2 = TensND.Tens([3.0 -0.7; -0.7 1.2])
const _HX_KW3 = [0.4, -0.7, 0.6]
const _HX_KW2 = [0.8, -0.5]

# (ellipsoid, conductivity, direction, name)
const _HX_KROUTES = (
    (_HX_KELL3, _HX_KISO3, _HX_KW3, "3-D isotropic"),
    (_HX_KELL3, _HX_KAN3, _HX_KW3, "3-D anisotropic"),
    (_HX_KELL2, _HX_KISO2, _HX_KW2, "2-D isotropic"),
    (_HX_KELL2, _HX_KAN2, _HX_KW2, "2-D anisotropic"),
)

@testset "Hill tensor at a point: conduction" begin

    @testset "Direct quadrature of the Green operator" begin
        for (ell, K, ŵ, name) in _HX_KROUTES, ρ in (3.0, 6.0)
            x = _hx_kpoint(ell, ŵ, ρ)
            @test _hx_krel(hill_tensor(ell, K, x), _hx_kdirect(K, ell, x)) < 1.0e-12
        end
    end

    @testset "Isotropic closed form against the anisotropic one" begin
        for (ell, K, ŵ) in ((_HX_KELL3, _HX_KISO3, _HX_KW3), (_HX_KELL2, _HX_KISO2, _HX_KW2)), ρ in (1.05, 1.5, 20.0)
            x = _hx_kpoint(ell, ŵ, ρ)
            @test _hx_krel(hill_tensor(ell, _hx_kdense(K), x), hill_tensor(ell, K, x)) < 1.0e-12
        end
    end

    @testset "Jump −n⊗n/(n·K·n) across the boundary" begin
        for (ell, K, ŵ, name) in _HX_KROUTES
            x = _hx_kpoint(ell, ŵ, 1.0)              # on the surface
            n = _hx_knormal(ell, x)
            P⁺ = hill_tensor(ell, K, (1 + 1.0e-10) * x)
            @test _hx_krel(P⁺ - hill_tensor(ell, K), -(n ⊗ n) / (n ⋅ K ⋅ n)) < 1.0e-8
        end
    end

    @testset "Far field: the dipole |Ω| G⁰(x)" begin
        # The next multipole is O(ρ⁻²) relative to the dipole.
        for (ell, K, ŵ, name) in _HX_KROUTES
            x = _hx_kpoint(ell, ŵ, 1.0e3)
            @test _hx_krel(hill_tensor(ell, K, x), _hx_kvolume(ell) * green_operator(K, x)) < 1.0e-5
        end
    end

    @testset "Ball and disc: the dipole field" begin
        for (ell, K, x) in (
                (Sphere(1.3), _HX_KISO3, [1.1, -0.9, 0.7]),
                (Sphere(1.3), _HX_KISO3, [4.0, 2.0, -3.0]),
                (Circle(1.3), _HX_KISO2, [1.2, -0.8]),
                (Circle(1.3), _HX_KISO2, [5.0, 3.0]),
            )
            @test _hx_krel(hill_tensor(ell, K, x), _HX_K.Interactions._pair_ball_iso(0.0, 1.3, x, K)) < 1.0e-12
        end
    end

    @testset "Harmonicity, symmetry; inside and on the boundary" begin
        for (ell, K, ŵ, name) in _HX_KROUTES
            Pin = hill_tensor(ell, K)
            for ρ in (1.02, 1.7, 40.0)
                P = hill_tensor(ell, K, _hx_kpoint(ell, ŵ, ρ))
                @test abs(tr(P ⋅ K)) ≤ 1.0e-13 * norm(P) * norm(K)
                @test _hx_krel(symmetric(P), P) < 1.0e-15
            end
            @test tr(Pin ⋅ K) ≈ 1 rtol = 1.0e-13
            P = hill_tensor(ell, K, _hx_kpoint(ell, ŵ, 0.6))
            @test TensND.basis(P) == ell.basis
            @test _hx_krel(P, Pin) < 1.0e-14
        end
        # ρ = 1 exactly counts as inside.
        for (ell, K, x) in (
                (Ellipsoid(3.0, 2.0, 1.0), _HX_KISO3, [3.0, 0.0, 0.0]),
                (Ellipsoid(3.0, 2.0, 1.0), _HX_KAN3, [0.0, 2.0, 0.0]),
                (Ellipsoid(2.0, 0.5), _HX_KISO2, [0.0, 0.5]),
                (Ellipsoid(2.0, 0.5), _HX_KAN2, [2.0, 0.0]),
            )
            @test _hx_krel(hill_tensor(ell, K, x), hill_tensor(ell, K)) < 1.0e-14
        end
    end

    @testset "ForwardDiff: a second gradient of a potential" begin
        # P = −∇∇Φ outside: ∂P_ij/∂x_k is symmetric in (i, j, k).
        for (ell, K, ŵ, name) in _HX_KROUTES
            d = length(ŵ)
            J = reshape(ForwardDiff.jacobian(x -> vec(_hx_karr(hill_tensor(ell, K, x))), _hx_kpoint(ell, ŵ, 1.3)), d, d, d)
            @test J ≈ permutedims(J, (3, 2, 1)) rtol = 1.0e-12
            @test J ≈ permutedims(J, (1, 3, 2)) rtol = 1.0e-12
        end
    end

    @testset "ForwardDiff: scaling and homogeneity" begin
        for (K, a, x) in (
                (_HX_KISO3, (3.0, 2.0, 1.0), [2.5, -2.0, 1.2]),
                (_HX_KAN3, (3.0, 2.0, 1.0), [2.5, -2.0, 1.2]),
                (_HX_KISO2, (2.0, 0.7), [1.9, -0.8]),
                (_HX_KAN2, (2.0, 0.7), [1.9, -0.8]),
            )
            # P(s a, s x) = P(a, x)
            f(s) = vec(_hx_karr(hill_tensor(Ellipsoid((s .* a)...), K, s * x)))
            @test norm(ForwardDiff.derivative(f, 1.0)) < 1.0e-12 * norm(f(1.0))
            # P(s K₀) = P(K₀)/s
            g(s) = vec(_hx_karr(hill_tensor(Ellipsoid(a...), s * _hx_kdense(K), x)))
            @test _hx_krel(ForwardDiff.derivative(g, 1.0), -g(1.0)) < 1.0e-12
        end
        h(s) = vec(_hx_karr(hill_tensor(_HX_KELL3, TensISO{3}(2.5s), _hx_kpoint(_HX_KELL3, _HX_KW3, 1.4))))
        @test _hx_krel(ForwardDiff.derivative(h, 1.0), -h(1.0)) < 1.0e-13
    end

    @testset "ForwardDiff: isotropic closed form against the anisotropic one" begin
        # p = (semi-axes, k, point)
        P3(p, wrap) = vec(_hx_karr(hill_tensor(Ellipsoid(p[1], p[2], p[3]), wrap(TensISO{3}(p[4])), p[5:7])))
        p3 = [3.0, 2.0, 1.0, 2.5, 2.5, -2.0, 1.2]
        @test _hx_krel(ForwardDiff.jacobian(p -> P3(p, _hx_kdense), p3), ForwardDiff.jacobian(p -> P3(p, identity), p3)) < 1.0e-10
        P2(p, wrap) = vec(_hx_karr(hill_tensor(Ellipsoid(p[1], p[2]), wrap(TensISO{2}(p[3])), p[4:5])))
        p2 = [2.0, 0.7, 2.5, 1.9, -0.8]
        @test _hx_krel(ForwardDiff.jacobian(p -> P2(p, _hx_kdense), p2), ForwardDiff.jacobian(p -> P2(p, identity), p2)) < 1.0e-10
    end

    @testset "ForwardDiff: second derivative along a ray" begin
        d2(f) = ForwardDiff.derivative(s -> ForwardDiff.derivative(f, s), 1.0)
        for (ell, K, ŵ) in ((_HX_KELL3, _HX_KISO3, _HX_KW3), (_HX_KELL2, _HX_KISO2, _HX_KW2))
            x = _hx_kpoint(ell, ŵ, 3.0)
            D = d2(s -> vec(_hx_karr(hill_tensor(ell, K, s * x))))
            @test _hx_krel(D, d2(s -> vec(_hx_karr(_hx_kdirect(K, ell, s * x))))) < 1.0e-11
        end
    end

    @testset "Random frames" begin
        # A rotation R of the whole problem: the components of P in the rotated
        # frame of the ellipsoid are those of P in the frame of `ell`. The
        # ellipsoid, the anisotropy and R are drawn independently.
        rng = Random.Xoshiro(20261212)
        Q, Q₀, R = _hx_krotation(rng, 3), _hx_krotation(rng, 3), _hx_krotation(rng, 3)
        S = randn(rng, 3, 3)
        Kd = S * S' + I
        ell, ellR = Ellipsoid(3.0, 2.0, 1.0, Q), Ellipsoid(3.0, 2.0, 1.0, R * Q)
        x = Q * [4.0, -1.5, 0.8]
        for (K, KR) in (
                (TensND.Tens(Kd, TensND.RotatedBasis(Q₀)), TensND.Tens(Kd, TensND.RotatedBasis(R * Q₀))),
                (_HX_KISO3, _HX_KISO3),
            )
            P = hill_tensor(ell, K, x)
            @test _hx_krel(hill_tensor(ellR, KR, R * x), TensND.Tens(TensND.components(P, ell.basis), ellR.basis)) < 1.0e-12
        end
        φ, ψ, θ = 2π * rand(rng), 2π * rand(rng), 2π * rand(rng)
        ell, ellR = Ellipsoid(2.0, 0.7; angle = φ), Ellipsoid(2.0, 0.7; angle = φ + θ)
        K2 = _hx_karr(_HX_KAN2)
        x = [1.6, 1.4]
        for (K, KR) in (
                (TensND.Tens(K2, TensND.RotatedBasis(ψ)), TensND.Tens(K2, TensND.RotatedBasis(ψ + θ))),
                (_HX_KISO2, _HX_KISO2),
            )
            P = hill_tensor(ell, K, x)
            PR = hill_tensor(ellR, KR, [cos(θ) -sin(θ); sin(θ) cos(θ)] * x)
            @test _hx_krel(PR, TensND.Tens(TensND.components(P, ell.basis), ellR.basis)) < 1.0e-12
        end
    end

    @testset "Symbolic ball and disc" begin
        Symbolics.@variables _hx_kr _hx_kk _hx_ky1 _hx_ky2 _hx_ky3
        vars3 = [_hx_kr, _hx_kk, _hx_ky1, _hx_ky2, _hx_ky3]
        vals3 = [1.3, 2.5, 1.1, -0.9, 0.7]
        P = hill_tensor(Sphere(_hx_kr), TensISO{3}(_hx_kk), [_hx_ky1, _hx_ky2, _hx_ky3])
        @test eltype(TensND.components(P)) <: Symbolics.Num
        f = Symbolics.build_function(vec(_hx_karr(P)), vars3; expression = Val(false))[1]
        @test f(vals3) ≈ vec(_hx_karr(hill_tensor(Sphere(1.3), _HX_KISO3, vals3[3:5]))) rtol = 1.0e-13
        vars2 = [_hx_kr, _hx_kk, _hx_ky1, _hx_ky2]
        vals2 = [1.3, 2.5, 1.2, -0.8]
        P = hill_tensor(Circle(_hx_kr), TensISO{2}(_hx_kk), [_hx_ky1, _hx_ky2])
        f = Symbolics.build_function(vec(_hx_karr(P)), vars2; expression = Val(false))[1]
        @test f(vals2) ≈ vec(_hx_karr(hill_tensor(Circle(1.3), _HX_KISO2, vals2[3:4]))) rtol = 1.0e-13
        # An anisotropic conductivity: the root is selected by a comparison.
        Ks = TensND.Tens([2_hx_kk 0.1_hx_kk 0; 0.1_hx_kk _hx_kk 0; 0 0 _hx_kk])
        @test_throws ArgumentError hill_tensor(Sphere(1.0), Ks, [3.0, 0.0, 0.0])
        @test_throws ArgumentError hill_tensor(Ellipsoid(3 * _hx_kr, 2 * _hx_kr, _hx_kr), _HX_KISO3, [4.0, 0.0, 0.0])
    end

    @testset "Entry: point forms, errors, inference" begin
        x = _hx_kpoint(_HX_KELL3, _HX_KW3, 1.3)
        @test _hx_karr(hill_tensor(_HX_KELL3, _HX_KAN3, TensND.Tens(x))) == _hx_karr(hill_tensor(_HX_KELL3, _HX_KAN3, x))
        @test_throws DimensionMismatch hill_tensor(_HX_KELL3, _HX_KISO3, [1.0, 2.0])
        @test_throws ArgumentError hill_tensor(Cylinder(1.0, 0.5), _HX_KISO3, [0.0, 3.0, 0.0])
        for (ell, K, ŵ, name) in _HX_KROUTES
            @inferred hill_tensor(ell, K, _hx_kpoint(ell, ŵ, 1.3))
            @inferred hill_tensor(ell, K, _hx_kpoint(ell, ŵ, 0.5))
        end
    end
end
