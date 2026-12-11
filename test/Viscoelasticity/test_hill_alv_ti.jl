using Test, MeanFieldHomogenization, TensND, LinearAlgebra, StaticArrays, ForwardDiff, Random

# =============================================================================
#  test_hill_alv_ti.jl: the aging Hill kernel of a spheroid or of a circular
#  cylinder against a transversely isotropic reference of the same axis, by
#  the mean over the polar angle alone (`hill_alv_ti.jl`), at orders 4 and 2.
#
#  References, independent of the route under test:
#   1. the mean over the half sphere of the directions (`_hill_kernel_aniso`),
#      which knows nothing of the axis;
#   2. a law constant in time: the elastic Hill tensor of a coaxial spheroid
#      in a transversely isotropic medium, in closed form (`hill_tensor`);
#   3. an isotropic law: the closed-form decoupling of `hill_kernel`;
#   4. ForwardDiff through the kernel against ForwardDiff through the separable
#      reference r̃⁻¹ ⊗ ℙ(T₁).
# =============================================================================

const _HAT_V = MeanFieldHomogenization.Viscoelasticity
const _HAT_RNG = Xoshiro(20261211)

_hat_r1(t, s) = exp(-(t - s) / (0.5 + s))
_hat_r2(t, s) = 1 / (1 + ((t - s) / (1 + 0.3s))^0.4)
_hat_mandel(t) = TensND.mandel(TensND.canonical_components(t))
_hat_block(M, d, p, q) = M[(d * (p - 1) + 1):(d * p), (d * (q - 1) + 1):(d * q)]
_hat_relerr(A, B) = norm(A - B) / norm(B)
function _hat_rotation(rng)
    Q = Matrix(qr(randn(rng, 3, 3)).Q)
    return det(Q) > 0 ? Q : -Q
end

_hat_T1(n) = TensTI{4}(40.0, 6.0, 3.0, 1.5, 2.0, n)
_hat_T2(n) = TensTI{4}(4.0, 16.0, -1.0, 5.5, 1.0, n)
_hat_law(n) = ViscoLaw((t, s) -> _hat_r1(t, s) * _hat_T1(n) + _hat_r2(t, s) * _hat_T2(n))
_hat_law2(n) = ViscoLaw((t, s) -> _hat_r1(t, s) * TensTI{2}(1.0, 20.0, n) + _hat_r2(t, s) * TensTI{2}(5.0, 0.5, n))

const _HAT_TIMES = collect(range(0.0, 5.0; length = 8))
const _HAT_E1, _HAT_E3 = (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)
const _HAT_R = _hat_rotation(_HAT_RNG)
# The shapes of each axis: (axis, coaxial shapes, shapes of another axis).
const _HAT_CASES = (
    (_HAT_E3, (Sphere(), Ellipsoid(1.0, 1.0, 0.2), Cylinder(1.0, 1.0, [0.0 1.0 0.0; 0.0 0.0 1.0; 1.0 0.0 0.0])), (Ellipsoid(4.0, 1.0, 1.0),)),
    (_HAT_E1, (Ellipsoid(4.0, 1.0, 1.0), Cylinder(1.0)), (Ellipsoid(1.0, 1.0, 0.2),)),
    (Tuple(_HAT_R[:, 3]), (Ellipsoid(1.0, 1.0, 0.2, _HAT_R),), (Ellipsoid(4.0, 1.0, 1.0, _HAT_R),)),
    (Tuple(_HAT_R[:, 1]), (Ellipsoid(4.0, 1.0, 1.0, _HAT_R),), (Ellipsoid(1.0, 1.0, 0.2, _HAT_R),)),
)
_hat_name(ell) = string(nameof(typeof(ell)), ell.semi_axes, ell.basis isa TensND.CanonicalBasis ? "" : " rotated")

@testset "aging Hill kernel, transversely isotropic reference: order 4" begin
    times = _HAT_TIMES
    for n in (_HAT_E3, _HAT_E1)
        @test minimum(eigvals(Symmetric(_hat_mandel(_hat_T1(n))))) > 0
        @test minimum(eigvals(Symmetric(_hat_mandel(_hat_T2(n))))) > 0
    end
    for (n, coaxial, others) in _HAT_CASES
        R = VolterraOperator(_hat_law(n), times)
        @test R.class isa TensTI{4, Float64, 5}
        M = Matrix(R)
        for ell in coaxial
            @testset "axis $n, $(_hat_name(ell))" begin
                P = _HAT_V._hill_kernel_op(ell, R)
                @test P.class isa TensTI{4, Float64, 6}
                @test Matrix(P) ≈ _HAT_V._hill_kernel_aniso(ell, M, Val(4)) rtol = 1.0e-7
            end
        end
        # A spheroid of another axis: the mean over the half sphere, as it is.
        for ell in others
            P = _HAT_V._hill_kernel_op(ell, R)
            @test P.class isa _HAT_V.DenseClass{4, 3}
            @test Matrix(P) == _HAT_V._hill_kernel_aniso(ell, M, Val(4))
        end
    end
    # Same polar rule on both routes, and an azimuth rule exact on the trigonometric
    # polynomials the transversely isotropic reference leaves: they agree to rounding.
    ell = Ellipsoid(1.0, 1.0, 0.2)
    R = VolterraOperator(_hat_law(_HAT_E3), times)
    @test _hat_relerr(Matrix(_HAT_V._hill_kernel_op(ell, R; nodes = 48)), _HAT_V._hill_kernel_aniso(ell, Matrix(R), Val(4); nodes = 48)) ≤ 1.0e-11
end

@testset "aging Hill kernel, transversely isotropic reference: a reference that is not major-symmetric" begin
    times = _HAT_TIMES
    A = VolterraOperator(ViscoLaw((t, s) -> _hat_r1(t, s) * _hat_T1(_HAT_E3)), times)
    B = VolterraOperator(ViscoLaw((t, s) -> _hat_r2(t, s) * _hat_T2(_HAT_E3)), times)
    R = A * B + B
    @test R.class isa TensTI{4}
    M = Matrix(R)
    asym(X) = norm(X - X') / norm(X)
    # the reference itself: its coupling c₁₂ ≠ c₂₁ off the diagonal of the instants
    @test maximum(asym(_hat_block(M, 6, p, q)) for p in 2:length(times) for q in 1:(p - 1)) > 1.0e-6
    for ell in (Ellipsoid(1.0, 1.0, 0.2), Sphere())
        P = _HAT_V._hill_kernel_op(ell, R)
        @test P.class isa TensTI{4, Float64, 6}
        Pg = _HAT_V._hill_kernel_aniso(ell, M, Val(4))
        @test Matrix(P) ≈ Pg rtol = 1.0e-7
        @test maximum(asym(_hat_block(Pg, 6, p, q)) for p in 2:length(times) for q in 1:(p - 1)) > 1.0e-6
    end
end

@testset "aging Hill kernel, transversely isotropic reference: constant and isotropic laws" begin
    times, N = _HAT_TIMES, length(_HAT_TIMES)
    for (n, coaxial, _) in _HAT_CASES[1:2], ell in coaxial
        ell isa Ellipsoid || continue
        # Constant in time: the elastic Hill tensor of a coaxial spheroid on the diagonal.
        T₁ = _hat_T1(n)
        P = Matrix(_HAT_V._hill_kernel_op(ell, VolterraOperator(T₁, times)))
        Pₑ = _hat_mandel(hill_tensor(ell, T₁))
        for p in 1:N
            @test _hat_block(P, 6, p, p) ≈ Pₑ rtol = 1.0e-7
        end
    end
    # An isotropic law stored in a transversely isotropic class: the closed form, on
    # the full matrix of the class (which rebuilds the values of the law to rounding).
    iso = ViscoLaw((t, s) -> TensISO{3}(3 * (10 + 5 * _hat_r1(t, s)), 2 * (4 + 3 * _hat_r2(t, s))))
    R = _HAT_V.convert_class(VolterraOperator(iso, times), TensTI{4}(1.0, 1.0, 0.0, 1.0, 1.0, _HAT_E3))
    @test R.class isa TensTI{4}
    for ell in (Sphere(), Ellipsoid(1.0, 1.0, 0.2))
        P = Matrix(_HAT_V._hill_kernel_op(ell, R))
        @test P == _HAT_V._hill_kernel_iso(ell, Matrix(R))
        @test P ≈ hill_kernel(ell, iso, times) rtol = 1.0e-14
    end
end

@testset "aging Hill kernel, transversely isotropic reference: order 2" begin
    times = _HAT_TIMES
    for (n, coaxial, others) in _HAT_CASES
        K = VolterraOperator(_hat_law2(n), times)
        @test K.class isa TensTI{2}
        M = Matrix(K)
        for ell in coaxial
            P = _HAT_V._hill_kernel_order2_op(ell, K)
            @test P.class isa TensTI{2}
            @test Matrix(P) ≈ _HAT_V._hill_kernel_aniso(ell, M, Val(2)) rtol = 1.0e-7
        end
        for ell in others
            P = _HAT_V._hill_kernel_order2_op(ell, K)
            @test P.class isa _HAT_V.DenseClass
            @test Matrix(P) == _HAT_V._hill_kernel_aniso(ell, M, Val(2))
        end
    end
end

@testset "aging Hill kernel, transversely isotropic reference: public entry and derivatives" begin
    times = collect(range(0.0, 5.0; length = 6))
    ell = Ellipsoid(1.0, 1.0, 0.2)
    law = _hat_law(_HAT_E3)
    @test hill_kernel(ell, law, times) ≈ Matrix(_HAT_V._hill_kernel_op(ell, VolterraOperator(law, times))) rtol = 1.0e-12
    # A separable law r(t, t′; p₁) T₁ and the spheroid (1, 1, p₂): against r̃⁻¹ ⊗ ℙ(T₁),
    # ℙ(T₁) the closed form of a coaxial spheroid.
    T₁ = _hat_T1(_HAT_E3)
    f(p) = hill_kernel(Ellipsoid(1.0, 1.0, p[2]), ViscoLaw((t, s) -> exp(-(t - s) / (p[1] + s)) * T₁), times)
    g(p) = kron(
        _HAT_V.volterra_inverse(trapezoidal_matrix(ViscoLaw((t, s) -> exp(-(t - s) / (p[1] + s))), times); block_size = 1),
        _hat_mandel(hill_tensor(Ellipsoid(1.0, 1.0, p[2]), T₁)),
    )
    @test f([0.5, 0.2]) ≈ g([0.5, 0.2]) rtol = 1.0e-7
    @test ForwardDiff.jacobian(f, [0.5, 0.2]) ≈ ForwardDiff.jacobian(g, [0.5, 0.2]) rtol = 1.0e-6
    # The weights of the polar directions: the polar rule of 2 × 48 nodes, exact on
    # the constants to 1e-12 for every aspect ratio (with 2 × 8: 3e-9 for the
    # sphere, 3.5e-7 for the prolate spheroid of ratio 4); the single direction
    # normal to the axis of a cylinder.
    for ell in (Sphere(), Ellipsoid(1.0, 1.0, 0.2), Ellipsoid(4.0, 1.0, 1.0))
        @test sum(last, _HAT_V._polar_directions(ell, 48)) ≈ 1 atol = 1.0e-12
    end
    @test _HAT_V._polar_directions(Cylinder(1.0), 8) == [(SVector(1.0, 0.0), 1.0)]
end
