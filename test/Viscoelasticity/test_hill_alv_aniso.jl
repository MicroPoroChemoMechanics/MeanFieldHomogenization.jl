using Test, MeanFieldHomogenization, TensND, LinearAlgebra, StaticArrays, ForwardDiff, Random

# =============================================================================
#  test_hill_alv_aniso.jl: the aging Hill kernel against a reference of any
#  anisotropy, by the mean over the directions (`direction_rules.jl`,
#  `hill_alv_aniso.jl`), at order 4 and at order 2, in space, in the plane and
#  for infinite cylinders.
#
#  References, independent of the code under test:
#   1. exact moments of the rules over the directions (polynomials in z, in
#      cos φ, and the moments of ζ ⊗ ζ over the sphere and the circle);
#   2. a separable law C(t, t′) = r(t, t′) C₁: the scalar Volterra operator
#      commutes with the tensors, so the kernel is r̃⁻¹ ⊗ ℙ(C₁), ℙ(C₁) the
#      elastic Hill tensor computed by the elastic code (`hill_tensor`);
#   3. any law: the diagonal blocks of the kernel are the elastic Hill tensors
#      of the diagonal blocks of the relaxation matrix (the diagonal of a
#      Volterra inverse is the inverse of the diagonal);
#   4. an isotropic law: the closed-form decoupling of `hill_kernel`;
#   5. a non-aging law: the Laplace-Carson transform of the step response of
#      the kernel is the elastic Hill tensor of the transformed moduli;
#   6. ForwardDiff through the kernel against ForwardDiff through reference 2.
# =============================================================================

const _HAA_V = MeanFieldHomogenization.Viscoelasticity
const _HAA_RNG = Xoshiro(20261210)

# Two aging scalar kernels.
_haa_r1(t, s) = exp(-(t - s) / (0.5 + s))
_haa_r2(t, s) = 1 / (1 + ((t - s) / (1 + 0.3s))^0.4)
_haa_r3(t, s) = (1 + 0.5s) / (1 + 0.5s + (t - s))

# A random symmetric positive definite matrix of eigenvalues spread
# geometrically from 1 to `contrast`.
function _haa_spd(rng, d, contrast)
    Q = Matrix(qr(randn(rng, d, d)).Q)
    return Matrix(Symmetric(Q * Diagonal(exp.(range(0, log(contrast); length = d))) * Q'))
end
# A random rotation of space.
function _haa_rotation(rng)
    Q = Matrix(qr(randn(rng, 3, 3)).Q)
    return det(Q) > 0 ? Q : -Q
end
# A 4-tensor of space (6×6) or of the plane (3×3) from its Kelvin-Mandel matrix.
_haa_tens4(M) = TensND.Tens(TensND.components(TensND.from_mandel(M)))
_haa_mandel(t) = TensND.mandel(TensND.canonical_components(t))
_haa_hill4(ell, C) = _haa_mandel(hill_tensor(ell, C; reltol = 1.0e-12, abstol = 1.0e-13))
_haa_hill2(ell, K) = Matrix(TensND.canonical_components(hill_tensor(ell, K)))
_haa_block(M, d, p, q) = M[(d * (p - 1) + 1):(d * p), (d * (q - 1) + 1):(d * q)]
_haa_relerr(A, B) = norm(A - B) / norm(B)
_haa_rinv(r, times) = _HAA_V.volterra_inverse(trapezoidal_matrix(ViscoLaw(r), times); block_size = 1)

const _HAA_C1 = _haa_tens4(_haa_spd(_HAA_RNG, 6, 30.0))
const _HAA_C2 = _haa_tens4(_haa_spd(_HAA_RNG, 6, 10.0))
const _HAA_C3 = _haa_tens4(_haa_spd(_HAA_RNG, 6, 10.0))
const _HAA_K1 = TensND.Tens(_haa_spd(_HAA_RNG, 3, 20.0))
const _HAA_K2 = TensND.Tens(_haa_spd(_HAA_RNG, 3, 5.0))
const _HAA_R = _haa_rotation(_HAA_RNG)
const _HAA_R_CYL = _haa_rotation(_HAA_RNG)
const _HAA_TIMES = collect(range(0.0, 5.0; length = 8))
const _HAA_N = length(_HAA_TIMES)
# The shapes of space: a sphere, flat, elongated, triaxial, and triaxial in a
# random frame (column i of the rotation carries semi-axis i).
const _HAA_SHAPES = (
    Sphere(), Ellipsoid(1.0, 1.0, 0.1), Ellipsoid(3.0, 1.0, 1.0), Ellipsoid(1.0, 0.5, 0.2), Ellipsoid(1.0, 0.5, 0.2, _HAA_R),
)
_haa_name(ell) = string(nameof(typeof(ell)), ell.semi_axes, ell.basis isa TensND.CanonicalBasis ? "" : " rotated")

@testset "aging Hill kernel, any reference: the rules over the directions" begin
    # Polar rule: the mean over z = cos θ ∈ [0, 1] integrates the polynomials,
    # whatever the grading toward the equator (ω ≪ 1) or the pole (ω ≫ 1). The
    # grading is made for the integrand of the kernel, a function of the direction
    # 𝑨⁻¹·ζ, not for zᵏ: on zᵏ, 16 nodes per panel reach 1e-12 for ω of order one,
    # and the extreme ratios need 48 (measured with 16: 3.6e-8 at ω = 1e-4, where
    # zᵏ grows as e^{kLu} on the band; 3.5e-7 at ω = 1e3, where the square root of
    # z = √(1 − s²) has its branch point at u ≈ 1.05 on the cap).
    for (ω, nodes) in ((1.0e-4, 48), (0.1, 16), (1.0, 16), (10.0, 48), (1.0e3, 48))
        z, s, w = _HAA_V._polar_rule(ω, nodes)
        @test length(w) == 2nodes
        @test sum(w) ≈ 1 atol = 1.0e-12
        @test maximum(abs, s .^ 2 .+ z .^ 2 .- 1) ≤ 1.0e-14
        @test all(>(0), w) && all(z -> 0 ≤ z ≤ 1, z)
        for k in 0:6
            @test sum(w .* z .^ k) ≈ 1 / (k + 1) atol = 1.0e-12
        end
    end
    # Azimuth rule over a full turn: mean of cos²φ = 1/2, cos⁴φ = 3/8, sin φ cos φ = 0.
    # Measured on the uniform mean, the trapezoidal rule in ψ converges as
    # e^{−n atanh(min(κ, 1/κ))}, the poles of dφ/dψ: exact for κ = 1, 1e-12 with
    # 128 nodes for κ = 3 and with 384 for κ = 0.1 (with 64: 3.8e-8 and 9e-3). The
    # kernel calls it with κ ≤ 1 the square root of the ratio of the two axes of
    # the rounder section.
    for (κ, nodes) in ((0.1, 384), (1.0, 64), (3.0, 128))
        rule = _HAA_V._azimuth_rule(κ, nodes, 2π)
        c, sn, w = first.(rule), getindex.(rule, 2), last.(rule)
        @test sum(w) ≈ 1 atol = 1.0e-13
        @test maximum(abs, c .^ 2 .+ sn .^ 2 .- 1) ≤ 1.0e-14
        @test sum(w .* c .^ 2) ≈ 1 / 2 atol = 1.0e-12
        @test sum(w .* c .^ 4) ≈ 3 / 8 atol = 1.0e-12
        @test sum(w .* c .* sn) ≈ 0 atol = 1.0e-12
    end
    # The directions ξ = 𝑨⁻¹·ζ: with ζ = 𝑨·ξ on the unit sphere (circle), the
    # means of ζ ⊗ ζ and of ζ₁⁴, ζ₁²ζ₂² are those of the uniform measure.
    sym(a) = (a + a') / 2
    for (ell, A) in (
            (Sphere(), Matrix(1.0I, 3, 3)),
            (Ellipsoid(1.0, 0.5, 0.2), Diagonal([1.0, 0.5, 0.2])),
            (Ellipsoid(1.0, 0.5, 0.2, _HAA_R), _HAA_R * Diagonal([1.0, 0.5, 0.2]) * _HAA_R'),
            (Ellipsoid(3.0, 1.0, 1.0), Diagonal([3.0, 1.0, 1.0])),
        )
        dirs = _HAA_V._alv_directions(ell, 32)
        @test length(dirs) == 4 * 32^2
        ζs = [A * collect(ξ) for (ξ, _) in dirs]
        w = last.(dirs)
        @test sum(w) ≈ 1 atol = 1.0e-13
        @test maximum(ζ -> abs(norm(ζ) - 1), ζs) ≤ 1.0e-13
        @test sum(w .* [ζ * ζ' for ζ in ζs]) ≈ I / 3 atol = 1.0e-12
        # the half sphere and its image carry the same even moments
        ζ′s = [_HAA_R' * ζ for ζ in ζs]
        @test sum(w .* [ζ[1]^4 for ζ in ζ′s]) ≈ 1 / 5 atol = 1.0e-12
        @test sum(w .* [ζ[1]^2 * ζ[2]^2 for ζ in ζ′s]) ≈ 1 / 15 atol = 1.0e-12
    end
    θ = 2π * rand(_HAA_RNG)
    Rθ = [cos(θ) -sin(θ); sin(θ) cos(θ)]
    for (ell, A) in ((Circle(), Matrix(1.0I, 2, 2)), (Ellipsoid(1.0, 0.3; angle = θ), Rθ * Diagonal([1.0, 0.3]) * Rθ'))
        dirs = _HAA_V._alv_directions(ell, 16)
        @test length(dirs) == 32
        ζs = [A * collect(ξ) for (ξ, _) in dirs]
        w = last.(dirs)
        @test sum(w) ≈ 1 atol = 1.0e-13
        @test maximum(ζ -> abs(norm(ζ) - 1), ζs) ≤ 1.0e-13
        @test sum(w .* [ζ * ζ' for ζ in ζs]) ≈ I / 2 atol = 1.0e-12
    end
    # An infinite cylinder: the directions of its section, b e₂ ⊗ e₂ + c e₃ ⊗ e₃
    # mapping them to the unit circle of the section.
    cyl = Cylinder(1.0, 0.4, _HAA_R_CYL)
    e = [_HAA_R_CYL[:, k] for k in 1:3]
    A = 1.0 * e[2] * e[2]' + 0.4 * e[3] * e[3]'
    dirs = _HAA_V._alv_directions(cyl, 16)
    ζs = [A * collect(ξ) for (ξ, _) in dirs]
    w = last.(dirs)
    @test sum(w) ≈ 1 atol = 1.0e-13
    @test maximum(ζ -> abs(dot(ζ, e[1])), ζs) ≤ 1.0e-14
    @test sum(w .* [ζ * ζ' for ζ in ζs]) ≈ (e[2] * e[2]' + e[3] * e[3]') / 2 atol = 1.0e-12
    # A shape with no rule over the directions is refused by name.
    @test_throws ArgumentError _HAA_V._alv_directions(EllipticCrack(1.0, 0.4), 4)
    @test_throws "no aging Hill kernel against an anisotropic reference" _HAA_V._alv_directions(EllipticCrack(1.0, 0.4), 4)
end

@testset "aging Hill kernel, any reference: the choice of the number of nodes" begin
    ladder = _HAA_V._ALV_NODE_LADDER
    # est(n) = 1 + 2⁻ⁿ: n is kept when 4 |2⁻ⁿ − 2⁻ⁿ⁺| ≤ rtol (1 + 2⁻ⁿ⁺), n⁺ the next
    # value of the ladder. rtol = 1e-8: 24 gives 4 (2⁻²⁴ − 2⁻³²) = 2.4e-7, 32 gives
    # 4 (2⁻³² − 2⁻⁴⁸) = 9.3e-10: 32. rtol = 1e-3: 8 gives 4 (2⁻⁸ − 2⁻¹²) = 1.5e-2,
    # 12 gives 4 (2⁻¹² − 2⁻¹⁶) = 9.2e-4: 12.
    @test _HAA_V._select_nodes(n -> [1 + 2.0^(-n)], 1.0e-8) == 32
    @test _HAA_V._select_nodes(n -> [1 + 2.0^(-n)], 1.0e-3) == 12
    # An estimate that never settles along the ladder is refused: n itself moves
    # by a third at least from one value to the next.
    @test all(4 * (ladder[k + 1] - ladder[k]) > 1.0e-8 * ladder[k + 1] for k in 1:(length(ladder) - 1))
    @test_throws ArgumentError _HAA_V._select_nodes(n -> [float(n)], 1.0e-8)
    @test_throws "has not converged" _HAA_V._select_nodes(n -> [float(n)], 1.0e-8)
end

@testset "aging Hill kernel, any reference: the strain matrices" begin
    # 𝑩(ξ) u is the Kelvin-Mandel vector of ξ ⊗ˢ u, in space and in the plane.
    for d in (3, 2)
        for _ in 1:3
            ξ, u = randn(_HAA_RNG, d), randn(_HAA_RNG, d)
            ε = TensND.mandel(TensND.Tens((ξ * u' + u * ξ') / 2))
            @test _HAA_V._strain_matrix(Val(4), SVector{d}(ξ)) * u ≈ ε rtol = 1.0e-14
            @test _HAA_V._strain_matrix(Val(2), SVector{d}(ξ)) == reshape(ξ, d, 1)
        end
    end
end

@testset "aging Hill kernel, any reference: order 4 in space" begin
    times, n = _HAA_TIMES, _HAA_N
    r̃₁⁻¹ = _haa_rinv(_haa_r1, times)
    separable = ViscoLaw((t, s) -> _haa_r1(t, s) * _HAA_C1)
    aging = ViscoLaw((t, s) -> _haa_r1(t, s) * _HAA_C1 + _haa_r2(t, s) * _HAA_C2)
    three = ViscoLaw((t, s) -> _haa_r1(t, s) * _HAA_C1 + _haa_r2(t, s) * _HAA_C2 + _haa_r3(t, s) * _HAA_C3)
    C̃ = trapezoidal_matrix(aging, times)
    # An isotropic aging law of two distinct kernels, for the closed form.
    iso = ViscoLaw((t, s) -> TensISO{3}(3 * (10 + 5 * _haa_r1(t, s)), 2 * (4 + 3 * _haa_r2(t, s))))
    C̃_iso = trapezoidal_matrix(iso, times)
    for ell in _HAA_SHAPES
        @testset "$(_haa_name(ell))" begin
            # Separable law: r̃₁⁻¹ ⊗ ℙ(C₁).
            Pₑ = _haa_hill4(ell, _HAA_C1)
            P_sep = hill_kernel(ell, separable, times)
            @test size(P_sep) == (6n, 6n)
            @test P_sep ≈ kron(r̃₁⁻¹, Pₑ) rtol = 1.0e-7
            # Non-separable law: diagonal blocks elastic, upper blocks zero.
            P = hill_kernel(ell, aging, times)
            for p in 1:n
                Cₚ = _haa_tens4(Matrix(Symmetric(_haa_block(C̃, 6, p, p))))
                @test _haa_block(P, 6, p, p) ≈ _haa_hill4(ell, Cₚ) rtol = 1.0e-7
                for q in (p + 1):n
                    @test all(iszero, _haa_block(P, 6, p, q))
                end
            end
            # The isotropic law through the general route: the closed form.
            @test _HAA_V._hill_kernel_aniso(ell, C̃_iso, Val(4)) ≈ hill_kernel(ell, iso, times) rtol = 1.0e-7
            # The kernel keeps the minor symmetries (Kelvin-Mandel blocks) but, as a
            # tensor of operators, loses the major one in general. A block (p, q),
            # p > q, is symmetric when the law is separable (r̃⁻¹[p, q] ℙ(C₁)), and also
            # for r₁ C₁ + r₂ C₂: in each direction the acoustic tensors of C₁ and C₂ are
            # diagonal in one basis by congruence, K = Wᵀ D W, so every block of the
            # Volterra inverse is W⁻¹ D′ W⁻ᵀ. A third tensor with a third aging kernel
            # breaks that basis, and the symmetry.
            asym(B) = norm(B - B') / norm(B)
            sub(M) = maximum(asym(_haa_block(M, 6, p, q)) for p in 2:n for q in 1:(p - 1))
            @test sub(P_sep) ≤ 1.0e-8
            @test sub(P) ≤ 1.0e-8
            @test sub(hill_kernel(ell, three, times)) > 1.0e-6
            # The second Hill kernel: ℚ̃ = C̃ − C̃ ℙ̃ C̃.
            @test second_hill_kernel(ell, aging, times) ≈ C̃ - C̃ * P * C̃ rtol = 1.0e-12
        end
    end
end

@testset "aging Hill kernel, any reference: the number of nodes" begin
    times, n = _HAA_TIMES, _HAA_N
    aging = ViscoLaw((t, s) -> _haa_r1(t, s) * _HAA_C1 + _haa_r2(t, s) * _HAA_C2)
    for ell in _HAA_SHAPES
        @testset "$(_haa_name(ell))" begin
            P₉₆ = hill_kernel(ell, aging, times; nodes = 96)
            errors = [_haa_relerr(hill_kernel(ell, aging, times; nodes = k), P₉₆) for k in (6, 12, 24)]
            @test issorted(errors; rev = true)
            @test _haa_relerr(hill_kernel(ell, aging, times), P₉₆) ≤ 1.0e-7
            # What `_node_count` relies on: the error of the kernel follows that of its
            # diagonal blocks, the elastic Hill tensors of the instantaneous moduli.
            for k in (8, 12, 16)
                Pₖ = hill_kernel(ell, aging, times; nodes = k)
                diagonal = maximum(_haa_relerr(_haa_block(Pₖ, 6, p, p), _haa_block(P₉₆, 6, p, p)) for p in 1:n)
                @test _haa_relerr(Pₖ, P₉₆) ≤ 4 * diagonal
            end
        end
    end
end

@testset "aging Hill kernel, any reference: a law constant in time" begin
    times, n = _HAA_TIMES, _HAA_N
    for ell in (Ellipsoid(1.0, 0.5, 0.2), Ellipsoid(1.0, 0.5, 0.2, _HAA_R))
        Q = second_hill_kernel(ell, heaviside_law(_HAA_C1), times)
        Qₑ = _haa_mandel(second_hill_tensor(ell, _HAA_C1))
        for p in 1:n, q in 1:p
            p == q ? (@test _haa_block(Q, 6, p, p) ≈ Qₑ rtol = 1.0e-7) : (@test maximum(abs, _haa_block(Q, 6, p, q)) ≤ 1.0e-10 * norm(Qₑ))
        end
    end
end

@testset "aging Hill kernel, any reference: the Laplace-Carson transform of a non-aging law" begin
    # C(t − t′) = C_a + C_b e^{−(t − t′)/τ}: the kernel of the step response,
    # P(tᵢ, 0) = Σⱼ ℙ̃ᵢⱼ (the rows of the trapezoidal matrix sum to the value at
    # t′ = 0), has the Laplace-Carson transform ℙ(C*(p)), C*(p) = C_a + C_b pτ/(1 + pτ).
    Ca, Cb = _haa_tens4(_haa_spd(_HAA_RNG, 6, 10.0)), _haa_tens4(_haa_spd(_HAA_RNG, 6, 10.0))
    τ, p = 1.0, 1.0
    times = collect(range(0.0, 20.0; length = 200))
    n, h = length(times), step(range(0.0, 20.0; length = 200))
    ell = Ellipsoid(1.0, 0.5, 0.2, _HAA_R)
    P = hill_kernel(ell, ViscoLaw((t, s) -> Ca + exp(-(t - s) / τ) * Cb), times; nodes = 12)
    step_response = [sum(_haa_block(P, 6, i, j) for j in 1:i) for i in 1:n]
    f = [p * exp(-p * t) * Pᵢ for (t, Pᵢ) in zip(times, step_response)]
    # trapezoidal rule on [0, tₙ], then the tail with P frozen at P(tₙ, 0)
    P̂ = h * (sum(f) - (f[1] + f[n]) / 2) + exp(-p * times[n]) * step_response[n]
    Pₑ = _haa_hill4(ell, Ca + p * τ / (1 + p * τ) * Cb)
    # Two errors of order h² ≈ 1e-2 with small constants: that of the trapezoidal
    # time discretization of the kernel, and that of the transform (the tail beyond
    # 20 is e⁻²⁰ ≈ 2e-9). Measured: 2e-4 with 200 instants, four times more with 100.
    @test P̂ ≈ Pₑ rtol = 1.0e-3
end

@testset "aging Hill kernel, any reference: order 2 in space" begin
    times, n = _HAA_TIMES, _HAA_N
    r̃₂⁻¹ = _haa_rinv(_haa_r2, times)
    separable = ViscoLaw((t, s) -> _haa_r2(t, s) * _HAA_K1)
    aging = ViscoLaw((t, s) -> _haa_r1(t, s) * _HAA_K1 + _haa_r2(t, s) * _HAA_K2)
    K̃ = trapezoidal_matrix(aging, times)
    iso = ViscoLaw((t, s) -> TensISO{3}(2 + _haa_r1(t, s) + 0.5 * _haa_r2(t, s)))
    K̃_iso = trapezoidal_matrix(iso, times)
    for ell in _HAA_SHAPES
        @testset "$(_haa_name(ell))" begin
            @test hill_kernel_order2(ell, separable, times) ≈ kron(r̃₂⁻¹, _haa_hill2(ell, _HAA_K1)) rtol = 1.0e-7
            P = hill_kernel_order2(ell, aging, times)
            @test size(P) == (3n, 3n)
            for p in 1:n
                Kₚ = TensND.Tens(Matrix(Symmetric(_haa_block(K̃, 3, p, p))))
                @test _haa_block(P, 3, p, p) ≈ _haa_hill2(ell, Kₚ) rtol = 1.0e-7
                for q in (p + 1):n
                    @test all(iszero, _haa_block(P, 3, p, q))
                end
            end
            @test _HAA_V._hill_kernel_aniso(ell, K̃_iso, Val(2)) ≈ hill_kernel_order2(ell, iso, times) rtol = 1.0e-7
            @test second_hill_kernel_order2(ell, aging, times) ≈ K̃ - K̃ * P * K̃ rtol = 1.0e-12
            @test _HAA_V.hill_kernel_order2_at(ell, K̃) == P
        end
    end
end

@testset "aging Hill kernel, any reference: the plane" begin
    times, n = _HAA_TIMES, _HAA_N
    r̃₁⁻¹ = _haa_rinv(_haa_r1, times)
    C₁ = _haa_tens4(_haa_spd(_HAA_RNG, 3, 20.0))
    K₁ = TensND.Tens(_haa_spd(_HAA_RNG, 2, 10.0))
    # an isotropic kernel of the plane stored as a general tensor of the plane
    iso = ViscoLaw((t, s) -> _haa_tens4(_haa_mandel(TensISO{2}(2 * (3 + _haa_r1(t, s)), 2 * (1 + _haa_r2(t, s))))))
    R_iso = VolterraOperator(iso, times)
    @test R_iso.class isa _HAA_V.DenseClass{4, 2}
    for ell in (Ellipsoid(1.0, 0.3), Ellipsoid(1.0, 0.3; angle = 2π * rand(_HAA_RNG)))
        R = VolterraOperator(ViscoLaw((t, s) -> _haa_r1(t, s) * C₁), times)
        P = _HAA_V._hill_kernel_op(ell, R)
        @test P.class isa _HAA_V.DenseClass{4, 2}
        @test size(Matrix(P)) == (3n, 3n)
        @test Matrix(P) ≈ kron(r̃₁⁻¹, _haa_hill4(ell, C₁)) rtol = 1.0e-7
        # Isotropic values stored dense: the closed form of the isotropic class.
        @test Matrix(_HAA_V._hill_kernel_op(ell, R_iso)) == Matrix(_HAA_V._hill_kernel_op(ell, _HAA_V.convert_class(R_iso, _HAA_V._ISO4_PLANE)))
        # Order 2.
        K = VolterraOperator(ViscoLaw((t, s) -> _haa_r1(t, s) * K₁), times)
        reference = kron(r̃₁⁻¹, _haa_hill2(ell, K₁))
        @test _HAA_V.hill_kernel_order2_at(ell, Matrix(K)) ≈ reference rtol = 1.0e-7
        @test Matrix(_HAA_V._hill_kernel_order2_op(ell, K)) ≈ reference rtol = 1.0e-7
    end
end

@testset "aging Hill kernel, any reference: infinite cylinders" begin
    times = _HAA_TIMES
    r̃₁⁻¹, r̃₂⁻¹ = _haa_rinv(_haa_r1, times), _haa_rinv(_haa_r2, times)
    for cyl in (Cylinder(1.0, 0.4), Cylinder(1.0), Cylinder(1.0, 0.4, _HAA_R_CYL))
        @testset "$(_haa_name(cyl))" begin
            @test hill_kernel(cyl, ViscoLaw((t, s) -> _haa_r1(t, s) * _HAA_C1), times) ≈ kron(r̃₁⁻¹, _haa_hill4(cyl, _HAA_C1)) rtol = 1.0e-7
            @test hill_kernel_order2(cyl, ViscoLaw((t, s) -> _haa_r2(t, s) * _HAA_K1), times) ≈ kron(r̃₂⁻¹, _haa_hill2(cyl, _HAA_K1)) rtol = 1.0e-7
        end
    end
end

@testset "aging Hill kernel, any reference: derivatives and inference" begin
    times = collect(range(0.0, 5.0; length = 6))
    # With respect to a parameter of the law and to a semi-axis, against the
    # derivative of the separable reference, differentiated through other code.
    f4(p) = hill_kernel(Ellipsoid(1.0, 0.5, p[2]), ViscoLaw((t, s) -> exp(-(t - s) / (p[1] + s)) * _HAA_C1), times; nodes = 24)
    g4(p) = kron(
        _HAA_V.volterra_inverse(trapezoidal_matrix(ViscoLaw((t, s) -> exp(-(t - s) / (p[1] + s))), times); block_size = 1),
        _haa_hill4(Ellipsoid(1.0, 0.5, p[2]), _HAA_C1),
    )
    @test ForwardDiff.jacobian(f4, [0.5, 0.2]) ≈ ForwardDiff.jacobian(g4, [0.5, 0.2]) rtol = 1.0e-7
    f2(p) = hill_kernel_order2(Ellipsoid(1.0, 0.5, p[2]), ViscoLaw((t, s) -> exp(-(t - s) / (p[1] + s)) * _HAA_K1), times; nodes = 24)
    g2(p) = kron(
        _HAA_V.volterra_inverse(trapezoidal_matrix(ViscoLaw((t, s) -> exp(-(t - s) / (p[1] + s))), times); block_size = 1),
        _haa_hill2(Ellipsoid(1.0, 0.5, p[2]), _HAA_K1),
    )
    @test ForwardDiff.jacobian(f2, [0.5, 0.2]) ≈ ForwardDiff.jacobian(g2, [0.5, 0.2]) rtol = 1.0e-7
    # Inference.
    C̃ = trapezoidal_matrix(ViscoLaw((t, s) -> _haa_r1(t, s) * _HAA_C1), times)
    ell = Ellipsoid(1.0, 0.5, 0.2)
    Bs = _HAA_V._strain_matrices(Val(4), Val(3))
    @inferred _HAA_V._hill_kernel_general(C̃, Bs, _HAA_V._alv_directions(ell, 4))
    @inferred _HAA_V._alv_directions(ell, 4)
    @inferred _HAA_V._alv_directions(Ellipsoid(1.0, 0.3), 4)
    @inferred _HAA_V._alv_directions(Cylinder(1.0, 0.4), 4)
    @inferred _HAA_V._hill_instantaneous(_HAA_V._instantaneous_blocks(C̃, Val(6)), Bs, _HAA_V._primal_directions(_HAA_V._alv_directions(ell, 4)))
    @inferred _HAA_V._hill_kernel_aniso(ell, C̃, Val(4))
end

@testset "aging Hill kernel, any reference: refusals" begin
    @test_throws DimensionMismatch _HAA_V._hill_kernel_aniso(Sphere(), zeros(10, 10), Val(4))
    # Instantaneous moduli that are not positive definite: some acoustic tensor is
    # singular and the mean over the directions does not settle.
    C = TensND.TensOrtho(20.0, 8.0, 6.0, 30.0, 7.0, 40.0, 5.0, 6.0, 7.0, TensND.CanonicalBasis{3, Float64}())
    @test minimum(eigvals(Symmetric(_haa_mandel(C)))) < 0
    @test_throws "has not converged" hill_kernel(Sphere(), heaviside_law(C), [0.0, 1.0]; rtol = 1.0e-8)
end
