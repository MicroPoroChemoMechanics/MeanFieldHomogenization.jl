using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using Random
import QuadGK
import StaticArrays
import Symbolics
import Tensors

# =============================================================================
#  Hill tensor at a point, inside or outside an ellipsoid, in an elastic matrix:
#  `hill_tensor(ell, C₀, x)`. The references are independent of the code under
#  test: a direct quadrature of the Green operator over the ellipsoid, the
#  closed form of a ball (`_pair_ball_iso` with a receiver of zero radius), the
#  jump −Γ(n) across the boundary, the dipole of the far field, the two routes
#  (isotropic closed form, anisotropic band integral) against each other, and
#  exact identities (scaling, symmetries, rotations).
# =============================================================================

const _HX = MeanFieldHomogenization
const _HX_EL = MeanFieldHomogenization.Elasticity

_hx_arr(t) = Array(TensND.canonical_components(t))
_hx_rel(A, B) = norm(A - B) / norm(B)
_hx_dense(C) = TensND.Tens(_hx_arr(C))
# x = A·(ρ ŵ): a point of the ellipsoid homothetic to `ell` in the ratio ρ.
_hx_point(ell, ŵ, ρ) = _hx_arr(_HX.Core.shape_tensor(ell) ⋅ TensND.Tens(ρ * normalize(ŵ)))
# Outward unit normal at the point x of the boundary: B⁻¹·x normalized, B = A·A.
function _hx_normal(ell, x)
    A = _HX.Core.shape_tensor(ell)
    m = inv(A ⋅ A) ⋅ TensND.Tens(x)
    return m / norm(m)
end
_hx_volume(ell::Ellipsoid{3}) = 4π / 3 * prod(ell.semi_axes)
_hx_volume(ell::Ellipsoid{2}) = π * prod(ell.semi_axes)

# ∫_Ω 𝔾⁰(x − y) dV_y: Gauss–Legendre in radius (and in cos θ), trapezoid in
# azimuth, on the nodes of the interaction quadrature. Accurate far enough from
# the surface (ρ ≥ 3), where the integrand is smooth.
_hx_direct(C₀, ell::Ellipsoid{3}, x; n = 24) = _hx_direct_sum(C₀, _HX.Interactions._region_nodes(ell, (n, n, 2n)), x)
_hx_direct(C₀, ell::Ellipsoid{2}, x; n = 40) = _hx_direct_sum(C₀, _HX.Interactions._region_nodes(ell, (n, 1, 2n)), x)
_hx_direct_sum(C₀, (pts, wts), x) =
    TensND.Tens(Array(sum(w * _HX.Core._green_operator(C₀, x - p) for (p, w) in zip(pts, wts))))

# The jump of the Hill tensor across a boundary of unit normal n.
_hx_gamma(C, n) = n ⊗ˢ inv(n ⋅ C ⋅ n) ⊗ˢ n

# A rotation drawn at random (det = +1).
function _hx_rotation(rng, d)
    F = qr(randn(rng, d, d))
    Q = Matrix(F.Q) * Diagonal(sign.(diag(F.R)))
    det(Q) < 0 && (Q[:, 1] .*= -1)
    return Q
end

const _HX_ELL3 = Ellipsoid(3.0, 2.0, 1.0; euler_angles = (0.3, 0.7, -0.4))
const _HX_ELL2 = Ellipsoid(2.0, 0.7; angle = 0.4)
const _HX_CISO3 = TensISO{3}(30.0, 8.0)
const _HX_CTI3 = TensTI{4}(10.0, 4.0, 3.0, 9.0, 2.5, (0.0, 0.6, 0.8))
const _HX_CISO2 = TensISO{2}(30.0, 8.0)
# A plane stiffness with no symmetry, from a positive definite Mandel matrix.
const _HX_CAN2 = TensND.from_mandel(
    StaticArrays.SMatrix{3, 3}([9.0 2.5 1.0; 2.5 6.0 -0.8; 1.0 -0.8 4.0]), TensND.CanonicalBasis{2, Float64}()
)
const _HX_W3 = [0.4, -0.7, 0.6]
const _HX_W2 = [0.8, -0.5]
const _HX_TIGHT = (abstol = 1.0e-12, reltol = 1.0e-10)

# (ellipsoid, stiffness, direction, name, closed form?)
const _HX_ROUTES = (
    (_HX_ELL3, _HX_CISO3, _HX_W3, "3-D isotropic", true),
    (_HX_ELL3, _HX_CTI3, _HX_W3, "3-D transversely isotropic", false),
    (_HX_ELL2, _HX_CISO2, _HX_W2, "2-D isotropic", true),
    (_HX_ELL2, _HX_CAN2, _HX_W2, "2-D anisotropic", false),
)

@testset "Hill tensor at a point: elasticity" begin

    @testset "Direct quadrature of the Green operator" begin
        for (ell, C, ŵ, name, closed) in _HX_ROUTES, ρ in (closed ? (3.0, 6.0) : (3.0,))
            x = _hx_point(ell, ŵ, ρ)
            @test _hx_rel(hill_tensor(ell, C, x), _hx_direct(C, ell, x)) < (closed ? 1.0e-12 : 1.0e-9)
        end
    end

    @testset "Isotropic closed form against the band integral" begin
        for (ell, C, ŵ) in ((_HX_ELL3, _HX_CISO3, _HX_W3), (_HX_ELL2, _HX_CISO2, _HX_W2)), ρ in (1.05, 1.5)
            x = _hx_point(ell, ŵ, ρ)
            P = hill_tensor(ell, C, x)
            @test _hx_rel(hill_tensor(ell, _hx_dense(C), x), P) < 1.0e-10
            @test _hx_rel(hill_tensor(ell, _hx_dense(C), x; _HX_TIGHT...), P) < 1.0e-12
        end
    end

    @testset "Jump −Γ(n) across the boundary" begin
        for (ell, C, ŵ, name) in _HX_ROUTES
            x = _hx_point(ell, ŵ, 1.0)               # on the surface
            P⁺ = hill_tensor(ell, C, (1 + 1.0e-10) * x; _HX_TIGHT...)
            P⁻ = hill_tensor(ell, C; _HX_TIGHT...)
            @test _hx_rel(P⁺ - P⁻, -_hx_gamma(C, _hx_normal(ell, x))) < 1.0e-8
        end
    end

    @testset "Far field: the dipole |Ω| 𝔾⁰(x)" begin
        # The next multipole is O(ρ⁻²) relative to the dipole.
        for (ell, C, ŵ, name) in _HX_ROUTES
            x = _hx_point(ell, ŵ, 1.0e3)
            @test _hx_rel(hill_tensor(ell, C, x), _hx_volume(ell) * green_operator(C, x)) < 1.0e-5
        end
    end

    @testset "Ball and disc: closed form of the interaction of balls" begin
        for (ell, C, x) in (
                (Sphere(1.3), _HX_CISO3, [1.1, -0.9, 0.7]),
                (Sphere(1.3), _HX_CISO3, [4.0, 2.0, -3.0]),
                (Circle(1.3), _HX_CISO2, [1.2, -0.8]),
                (Circle(1.3), _HX_CISO2, [5.0, 3.0]),
            )
            @test _hx_rel(hill_tensor(ell, C, x), _HX.Interactions._pair_ball_iso(0.0, 1.3, x, C)) < 1.0e-12
        end
    end

    @testset "Symmetries; inside and on the boundary" begin
        for (ell, C, ŵ, name) in _HX_ROUTES
            P = hill_tensor(ell, C, _hx_point(ell, ŵ, 1.3))
            @test _hx_rel(minorsymmetric(P), P) < 1.0e-14
            @test _hx_rel(majorsymmetric(P), P) < 1.0e-14
            Pin = hill_tensor(ell, C)
            P = hill_tensor(ell, C, _hx_point(ell, ŵ, 0.6))
            @test TensND.basis(P) == ell.basis
            @test _hx_rel(P, Pin) < 1.0e-14
            @test _hx_rel(hill_tensor(ell, C, zeros(length(ŵ))), Pin) < 1.0e-14
        end
        # ρ = 1 exactly counts as inside.
        for (ell, C, x) in (
                (Ellipsoid(3.0, 2.0, 1.0), _HX_CISO3, [3.0, 0.0, 0.0]),
                (Ellipsoid(3.0, 2.0, 1.0), _HX_CTI3, [0.0, 0.0, 1.0]),
                (Ellipsoid(2.0, 0.5), _HX_CISO2, [0.0, 0.5]),
                (Ellipsoid(2.0, 0.5), _HX_CAN2, [2.0, 0.0]),
            )
            @test _hx_rel(hill_tensor(ell, C, x), hill_tensor(ell, C)) < 1.0e-14
        end
    end

    @testset "ForwardDiff: scaling of the ellipsoid and the point" begin
        # ℙ(s a, s x) = ℙ(a, x): the derivative in s vanishes.
        for (C, a, x) in (
                (_HX_CISO3, (3.0, 2.0, 1.0), [2.5, -2.0, 1.2]),
                (_HX_CTI3, (3.0, 2.0, 1.0), [2.5, -2.0, 1.2]),
                (_HX_CISO2, (2.0, 0.7), [1.9, -0.8]),
                (_HX_CAN2, (2.0, 0.7), [1.9, -0.8]),
            )
            f(s) = vec(_hx_arr(hill_tensor(Ellipsoid((s .* a)...), C, s * x; _HX_TIGHT...)))
            @test norm(ForwardDiff.derivative(f, 1.0)) < 1.0e-12 * norm(f(1.0))
        end
    end

    @testset "ForwardDiff: homogeneity in the moduli" begin
        # ℙ(s ℂ₀) = ℙ(ℂ₀)/s: the derivative at s = 1 is −ℙ.
        for (ell, C, ŵ, name) in _HX_ROUTES
            x = _hx_point(ell, ŵ, 1.4)
            g(s) = vec(_hx_arr(hill_tensor(ell, s * _hx_dense(C), x; _HX_TIGHT...)))
            @test _hx_rel(ForwardDiff.derivative(g, 1.0), -g(1.0)) < 1.0e-12
        end
        h(s) = vec(_hx_arr(hill_tensor(_HX_ELL3, TensISO{3}(30s, 8s), _hx_point(_HX_ELL3, _HX_W3, 1.4))))
        @test _hx_rel(ForwardDiff.derivative(h, 1.0), -h(1.0)) < 1.0e-13
        h2(s) = vec(_hx_arr(hill_tensor(_HX_ELL2, TensISO{2}(30s, 8s), _hx_point(_HX_ELL2, _HX_W2, 1.4))))
        @test _hx_rel(ForwardDiff.derivative(h2, 1.0), -h2(1.0)) < 1.0e-13
    end

    @testset "ForwardDiff: closed form against the band integral" begin
        # p = (semi-axes, α, β, point): the isotropic closed form and the
        # quadrature route on the same stiffness given as a dense tensor.
        P3(p, wrap) = vec(_hx_arr(hill_tensor(Ellipsoid(p[1], p[2], p[3]), wrap(TensISO{3}(p[4], p[5])), p[6:8]; _HX_TIGHT...)))
        p3 = [3.0, 2.0, 1.0, 30.0, 8.0, 2.5, -2.0, 1.2]
        @test _hx_rel(ForwardDiff.jacobian(p -> P3(p, _hx_dense), p3), ForwardDiff.jacobian(p -> P3(p, identity), p3)) < 1.0e-10
        P2(p, wrap) = vec(_hx_arr(hill_tensor(Ellipsoid(p[1], p[2]), wrap(TensISO{2}(p[3], p[4])), p[5:6]; _HX_TIGHT...)))
        p2 = [2.0, 0.7, 30.0, 8.0, 1.9, -0.8]
        @test _hx_rel(ForwardDiff.jacobian(p -> P2(p, _hx_dense), p2), ForwardDiff.jacobian(p -> P2(p, identity), p2)) < 1.0e-10
    end

    @testset "ForwardDiff: second derivative along a ray" begin
        x = _hx_point(_HX_ELL3, _HX_W3, 3.0)
        d2(f) = ForwardDiff.derivative(s -> ForwardDiff.derivative(f, s), 1.0)
        D = d2(s -> vec(_hx_arr(hill_tensor(_HX_ELL3, _HX_CISO3, s * x))))
        @test _hx_rel(D, d2(s -> vec(_hx_arr(_hx_direct(_HX_CISO3, _HX_ELL3, s * x))))) < 1.0e-11
    end

    @testset "Random frames" begin
        # A rotation R of the whole problem rotates the tensor: its components
        # in the rotated frame of the ellipsoid are those of ℙ in the frame of
        # `ell`. The ellipsoid, the anisotropy and R are drawn independently.
        rng = Random.Xoshiro(20261211)
        Q, Q₀, R = _hx_rotation(rng, 3), _hx_rotation(rng, 3), _hx_rotation(rng, 3)
        ν = normalize(randn(rng, 3))
        Cd = _hx_arr(_HX_CTI3)
        ell, ellR = Ellipsoid(3.0, 2.0, 1.0, Q), Ellipsoid(3.0, 2.0, 1.0, R * Q)
        x = Q * [4.0, -1.5, 0.8]
        for (C, CR) in (
                (TensTI{4}(10.0, 4.0, 3.0, 9.0, 2.5, ν), TensTI{4}(10.0, 4.0, 3.0, 9.0, 2.5, R * ν)),
                (TensND.Tens(Cd, TensND.RotatedBasis(Q₀)), TensND.Tens(Cd, TensND.RotatedBasis(R * Q₀))),
                (_HX_CISO3, _HX_CISO3),
            )
            P = hill_tensor(ell, C, x)
            @test _hx_rel(hill_tensor(ellR, CR, R * x), TensND.Tens(TensND.components(P, ell.basis), ellR.basis)) < 1.0e-12
        end
        φ, ψ, θ = 2π * rand(rng), 2π * rand(rng), 2π * rand(rng)
        ell, ellR = Ellipsoid(2.0, 0.7; angle = φ), Ellipsoid(2.0, 0.7; angle = φ + θ)
        C2 = _hx_arr(_HX_CAN2)
        x = [1.6, 1.4]
        for (C, CR) in (
                (TensND.Tens(C2, TensND.RotatedBasis(ψ)), TensND.Tens(C2, TensND.RotatedBasis(ψ + θ))),
                (_HX_CISO2, _HX_CISO2),
            )
            P = hill_tensor(ell, C, x)
            PR = hill_tensor(ellR, CR, [cos(θ) -sin(θ); sin(θ) cos(θ)] * x)
            @test _hx_rel(PR, TensND.Tens(TensND.components(P, ell.basis), ellR.basis)) < 1.0e-12
        end
    end

    @testset "Symbolic ball and disc" begin
        Symbolics.@variables _hx_r _hx_α _hx_β _hx_x1 _hx_x2 _hx_x3
        vars3 = [_hx_r, _hx_α, _hx_β, _hx_x1, _hx_x2, _hx_x3]
        vals3 = [1.3, 30.0, 8.0, 1.1, -0.9, 0.7]
        P = hill_tensor(Sphere(_hx_r), TensISO{3}(_hx_α, _hx_β), [_hx_x1, _hx_x2, _hx_x3])
        @test eltype(TensND.components(P)) <: Symbolics.Num
        f = Symbolics.build_function(vec(_hx_arr(P)), vars3; expression = Val(false))[1]
        @test f(vals3) ≈ vec(_hx_arr(hill_tensor(Sphere(1.3), _HX_CISO3, vals3[4:6]))) rtol = 1.0e-12
        vars2 = [_hx_r, _hx_α, _hx_β, _hx_x1, _hx_x2]
        vals2 = [1.3, 30.0, 8.0, 1.2, -0.8]
        P = hill_tensor(Circle(_hx_r), TensISO{2}(_hx_α, _hx_β), [_hx_x1, _hx_x2])
        f = Symbolics.build_function(vec(_hx_arr(P)), vars2; expression = Val(false))[1]
        @test f(vals2) ≈ vec(_hx_arr(hill_tensor(Circle(1.3), _HX_CISO2, vals2[4:5]))) rtol = 1.0e-12
        # Any other shape: the confocal parameter is the root of a cubic.
        @test_throws ArgumentError hill_tensor(Ellipsoid(3 * _hx_r, 2 * _hx_r, _hx_r), _HX_CISO3, [4.0, 0.0, 0.0])
        @test_throws ArgumentError hill_tensor(Ellipsoid(2 * _hx_r, _hx_r), _HX_CISO2, [4.0, 0.0])
    end

    @testset "Entry: point forms, keywords, errors, inference" begin
        x = _hx_point(_HX_ELL3, _HX_W3, 1.3)
        P = hill_tensor(_HX_ELL3, _HX_CISO3, x)
        @test _hx_arr(hill_tensor(_HX_ELL3, _HX_CISO3, TensND.Tens(x))) == _hx_arr(P)
        # the same point as a vector written in the frame of the ellipsoid
        xℓ = TensND.Tens(TensND.components(TensND.Tens(x), _HX_ELL3.basis), _HX_ELL3.basis)
        @test _hx_rel(hill_tensor(_HX_ELL3, _HX_CISO3, xℓ), P) < 1.0e-14
        @test _hx_rel(
            hill_tensor(_HX_ELL3, _HX_CTI3, x; abstol = 1.0e-9, reltol = 1.0e-7, maxiters = 10^5),
            hill_tensor(_HX_ELL3, _HX_CTI3, x; _HX_TIGHT...)
        ) < 1.0e-6
        @test_throws DimensionMismatch hill_tensor(_HX_ELL3, _HX_CISO3, [1.0, 2.0])
        @test_throws DimensionMismatch hill_tensor(_HX_ELL2, _HX_CISO2, [1.0, 2.0, 3.0])
        @test_throws ArgumentError hill_tensor(Cylinder(1.0, 0.5), _HX_CISO3, [0.0, 3.0, 0.0])
        for (ell, C, ŵ, name) in _HX_ROUTES
            @inferred hill_tensor(ell, C, _hx_point(ell, ŵ, 1.3))
            @inferred hill_tensor(ell, C, _hx_point(ell, ŵ, 0.5))
        end
    end

    @testset "Confocal parameter" begin
        # Σ yᵢ²/(aᵢ² + λ) = 1, a decreasing function of λ > −min aᵢ²: one root.
        for ell in (Ellipsoid(3.0, 2.0, 1.0), Ellipsoid(2.0, 0.7), Ellipsoid(big"3.0", big"2.0", big"1.0"), Ellipsoid(big"2.0", big"0.7"))
            a = collect(ell.semi_axes)
            T = eltype(a)
            ŵ = normalize(T.(length(a) == 3 ? _HX_W3 : _HX_W2))
            for ρ in (1 + T(1.0e-9), T(1.01), T(2), T(1.0e3), T(1.0e6))
                y = a .* (ρ * ŵ)
                λ = _HX_EL._confocal_parameter(ell, y)
                @test λ isa T
                @test λ > 0
                @test abs(sum(y .^ 2 ./ (a .^ 2 .+ λ)) - 1) ≤ 8 * eps(T)
            end
        end
        # A sphere: λ = |y|² − r².
        @test _HX_EL._confocal_parameter(Sphere(1.5), [2.0, -1.0, 3.0]) ≈ 14 - 2.25 rtol = 1.0e-15
    end

    @testset "Newton's second potentials" begin
        for ell in (Ellipsoid(3.0, 2.0, 1.0), Ellipsoid(1.5, 1.5, 0.4), Ellipsoid(2.0, 0.7), Ellipsoid(1.0, 0.2))
            a = StaticArrays.SVector(ell.semi_axes)
            d = length(a)
            N = _HX_EL._newton_pairs(ell)
            𝒩 = _HX_EL._newton_tensor(ell, Float64)
            # 3N_ii + Σ_{j≠i} N_ij = 1/aᵢ²: 𝒩 ⊡ 𝟏 = B⁻¹, in the frame of `ell`.
            @test _hx_rel(𝒩 ⊡ one(Tensors.SymmetricTensor{2, d, Float64}), _HX_EL._principal_tensor(1 ./ a .^ 2)) < 1.0e-14
            # N_ij = (det A / 2) ∫₀^∞ ds / ((aᵢ² + s)(aⱼ² + s) √Π(aₖ² + s)), and the
            # components of 𝒩 they make, read by index (the reference itself).
            Nref(i, j) = prod(a) / 2 *
                first(QuadGK.quadgk(s -> 1 / ((a[i]^2 + s) * (a[j]^2 + s) * sqrt(prod(a .^ 2 .+ s))), 0.0, Inf; rtol = 1.0e-13))
            for i in 1:d, j in 1:d
                @test N[i, j] ≈ Nref(i, j) rtol = 1.0e-11
                if i == j
                    @test 𝒩[i, i, i, i] ≈ 3 * Nref(i, i) rtol = 1.0e-11
                else
                    @test 𝒩[i, i, j, j] ≈ Nref(i, j) rtol = 1.0e-11
                    @test 𝒩[i, j, i, j] ≈ Nref(i, j) rtol = 1.0e-11
                end
            end
        end
    end

    @testset "Products of the closed form" begin
        # _sbox(a, b) = (a ⊠ˢ b + b ⊠ˢ a)/2 and _principal_tensor(q) = Σ qᵢ eᵢ⊗eᵢ,
        # against TensND's products on the same components.
        for d in (2, 3)
            a = Tensors.SymmetricTensor{2, d}((i, j) -> 1.0 + i + 2j + i * j)
            b = Tensors.SymmetricTensor{2, d}((i, j) -> (i == j ? 2.0 : 0.3 * (i + j)))
            ta, tb = TensND.Tens(Array(a)), TensND.Tens(Array(b))
            @test _hx_rel(TensND.Tens(Array(_HX_EL._sbox(a, b))), (ta ⊠ˢ tb + tb ⊠ˢ ta) / 2) < 1.0e-15
            q = StaticArrays.SVector(ntuple(i -> 1.5 * i, d))
            @test Array(_HX_EL._principal_tensor(q)) == Diagonal(collect(q))
        end
    end
end
