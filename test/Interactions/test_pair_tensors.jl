using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff

# =============================================================================
#  test_pair_tensors.jl — two-inclusion interaction tensors 𝕋^{ab}.
#
#  Coverage:
#   1. Green operator 𝔾⁰ against the dual-number derivative of
#      `green_gradient_iso` (and a centered difference as a cross-check),
#      including the leading MINUS of the Brisard convention.
#   2. Zero isotropic part: T_iijj = T_ijij = 0 (elasticity), tr 𝕋 = 0
#      (conduction) — the invariant behind "cubic arrays keep the Mori-Tanaka
#      bulk modulus".
#   3. Closed form vs the product-quadrature oracle, in the four
#      physics × dimension combinations.
#   4. Multipole expansion reproduces the closed form exactly for ball pairs,
#      and converges at the expected rate for general ellipsoids.
#   5. Self term: 𝕋^{aa} = +ℙ, exactly.
#   5b. The convention pinned to its normative source: Brisard, Bertin &
#      Legoll (2023), Eq. (26) (two disks, conduction) and Eq. (11) (the
#      Fourier symbol).  These are what stop the sign from drifting again.
#   6. Far-field decay R⁻³ (3D) / R⁻² (2D) and the ρ² finite-size correction.
#   7. Frame equivariance under a rigid rotation of the pair.
#   8. Asymmetric case: unequal radii, off-axis separation.
#   9. Error paths: overlapping regions, anisotropic reference, bad shape.
#  10. ForwardDiff through the kernel (separation and moduli).
# =============================================================================

const RTOL_QUAD = 1.0e-10
const ATOL_ZERO = 1.0e-12
const 𝟏 = TensISO{3}(1.0)           # order-2 identity
const 𝕀 = TensISO{3}(1.0, 1.0)      # order-4 symmetric identity

# Reference media used throughout: k = 1, μ = 1 (elasticity), σ₀ = 2
# (conduction).  `TensISO{3}(α, β)` is 3k J + 2μ K with α = 3k, β = 2μ.
_C3() = TensISO{3}(3.0, 2.0)
_C2() = TensISO{2}(3.0, 2.0)
_K3() = TensISO{3}(2.0)
_K2() = TensISO{2}(2.0)

_ball(a) = Ellipsoid(a)
_disk(a) = Ellipsoid(a, a)

@testset "Green operator — consistency with the Green gradient" begin
    C₀ = _C3()
    x = [1.3, -0.7, 2.1]
    h = 1.0e-5
    # 𝔾⁰_ijkl = -[∂²G_ik/∂x_j∂x_l]_{(ij)(kl)}: differentiate ∂G/∂x once more,
    # and negate — the minus is the convention of Brisard et al. (2023),
    # Eq. (9), and this test is where it is checked against a raw derivative.
    dG = k -> begin
        xp = copy(x); xp[k] += h
        xm = copy(x); xm[k] -= h
        (green_gradient_iso(C₀, xp) .- green_gradient_iso(C₀, xm)) ./ (2h)
    end
    _sym_neg(H) = [
        -(H[i, k, j, l] + H[j, k, i, l] + H[i, l, j, k] + H[j, l, i, k]) / 4
            for i in 1:3, j in 1:3, k in 1:3, l in 1:3
    ]
    G = green_operator_iso(C₀, x)
    # The second derivative by dual numbers: exact, so the agreement is to
    # rounding. H[i, k, j, l] = ∂(∂G_ik/∂x_j)/∂x_l.
    J = ForwardDiff.jacobian(y -> vec(Array(green_gradient_iso(C₀, y))), x)
    @test maximum(abs, Array(G) .- _sym_neg(reshape(J, 3, 3, 3, 3))) < 1.0e-13 * maximum(abs, Array(G))
    # The centered difference (step ≈ ε^(1/3)·|x|) as an independent cross-check
    # of the dual computation, at the accuracy of its truncation error.
    H = [dG(l)[i, k, j] for i in 1:3, k in 1:3, j in 1:3, l in 1:3]
    @test maximum(abs, Array(G) .- _sym_neg(H)) < 1.0e-6 * maximum(abs, Array(G))
    # …and it is a `Tens`, like every other tensor-valued public entry point.
    @test G isa TensND.AbstractTens{4, 3}
end

@testset "Green operator — conduction kernels are traceless" begin
    x3 = [1.0, -2.0, 0.5]
    @test tr(green_operator_iso(_K3(), x3)) ≈ 0.0 atol = ATOL_ZERO
    x2 = [1.0, -2.0]
    @test tr(green_operator_iso(_K2(), x2)) ≈ 0.0 atol = ATOL_ZERO
end

@testset "𝕋^{ab} — vanishing isotropic part (elasticity)" begin
    # Bieniek et al. (2024), App. B: the interaction tensor of two balls has a
    # strictly zero isotropic part.  This is why the effective bulk modulus of
    # a cubic array coincides exactly with the Mori-Tanaka estimate.
    C₀ = _C3()
    for r in ([0.0, 0.0, 5.0], [3.0, -4.0, 2.0], [1.0, 1.0, 1.0] .* 4)
        𝕋 = interaction_tensor(_ball(1.0), _ball(0.7), r, C₀)
        @test 𝟏 ⊡ 𝕋 ⊡ 𝟏 ≈ 0.0 atol = ATOL_ZERO     # Tᵢᵢⱼⱼ
        @test 𝕋 ⊙ 𝕀 ≈ 0.0 atol = ATOL_ZERO         # Tᵢⱼᵢⱼ, 𝕋 having the minor symmetries
    end
end

@testset "𝕋^{ab} — vanishing isotropic part (conduction)" begin
    @test tr(components(interaction_tensor(_ball(1.0), _ball(0.7), [1.0, 2.0, 3.0], _K3()))) ≈
        0.0 atol = ATOL_ZERO
    @test tr(components(interaction_tensor(_disk(1.0), _disk(0.7), [2.0, 3.0], _K2()))) ≈
        0.0 atol = ATOL_ZERO
end

@testset "𝕋^{ab} — closed form vs product quadrature" begin
    # The quadrature back-end integrates the Green operator over both regions
    # with no closed-form input, so agreement validates the analytical kernels
    # end to end (including the ρ² finite-size correction).
    # The 3D rule converges spectrally: at this separation the relative error
    # is 3.8e-9 with 8 radial/polar nodes, 1.6e-11 with 10 and 1.3e-13 with 12.
    # Ten nodes buys a 1e-10 gate at a quarter of the cost of twelve.
    cases = (
        ("3D elasticity", _ball(1.0), _ball(0.8), [1.0, 2.0, 3.0], _C3(), (10, 10, 20)),
        ("3D conduction", _ball(1.0), _ball(0.8), [1.0, 2.0, 3.0], _K3(), (10, 10, 20)),
        ("2D elasticity", _disk(1.0), _disk(0.8), [2.0, 3.0], _C2(), (10, 8, 32)),
        ("2D conduction", _disk(1.0), _disk(0.8), [2.0, 3.0], _K2(), (8, 8, 24)),
    )
    for (name, ia, ib, r, P₀, nodes) in cases
        @testset "$name" begin
            A = components(interaction_tensor(ia, ib, r, P₀))
            Q = components(interaction_tensor(ia, ib, r, P₀; method = :quadrature, nodes = nodes))
            @test maximum(abs.(A .- Q)) < RTOL_QUAD * maximum(abs.(A))
        end
    end
end

@testset "𝕋^{ab} — multipole is exact for ball pairs" begin
    # For balls the multipole series terminates at the second moment (the
    # elastic Green function is biharmonic), so `:multipole` must reproduce
    # the closed form to machine precision — not merely approximate it.
    for (ia, ib, r, P₀) in (
            (_ball(1.0), _ball(0.6), [1.0, 2.0, 3.0], _C3()),
            (_ball(1.0), _ball(0.6), [1.0, 2.0, 3.0], _K3()),
            (_disk(1.0), _disk(0.6), [2.0, 3.0], _C2()),
            (_disk(1.0), _disk(0.6), [2.0, 3.0], _K2()),
        )
        A = components(interaction_tensor(ia, ib, r, P₀))
        M = components(interaction_tensor(ia, ib, r, P₀; method = :multipole))
        @test maximum(abs.(A .- M)) < 1.0e-14 * maximum(abs.(A))
    end
end

@testset "𝕋^{ab} — multipole convergence for general ellipsoids" begin
    # Here the series does NOT terminate: order 2 must converge to the
    # quadrature value faster than order 0, and both must improve with
    # separation.
    C₀ = _C3()
    ea, eb = Ellipsoid(1.0, 0.6, 0.4), Ellipsoid(0.8, 0.8, 0.3)
    errs2 = Float64[]
    errs0 = Float64[]
    for R in (6.0, 24.0)
        r = [0.0, 0.0, R]
        Q = components(interaction_tensor(ea, eb, r, C₀; method = :quadrature, nodes = (8, 8, 16)))
        M2 = components(interaction_tensor(ea, eb, r, C₀; method = :multipole, order = 2))
        M0 = components(interaction_tensor(ea, eb, r, C₀; method = :multipole, order = 0))
        s = maximum(abs.(Q))
        push!(errs2, maximum(abs.(M2 .- Q)) / s)
        push!(errs0, maximum(abs.(M0 .- Q)) / s)
    end
    @test all(errs2 .< errs0)                 # order 2 beats order 0 everywhere
    @test issorted(errs2; rev = true)         # and both converge with distance
    @test issorted(errs0; rev = true)
    @test errs2[end] < 1.0e-4
end

@testset "𝕋^{ab} — multipole moment carries derivatives" begin
    # The second-moment term was contracted through `eigen` of the moment
    # stripped to Float64: a derivative with respect to a semi-axis lost the
    # share of the moment, and a second derivative threw. The reference is the
    # Hessian of the Green operator, by nested ForwardDiff on the kernel itself,
    # contracted with the moments here: 𝕋 = V_b [𝔾⁰ + ½ (M²_a + M²_b) : ∇∇𝔾⁰].
    C₀ = _C3()
    r = [0.3, 0.2, 6.0]
    ea = Ellipsoid(1.0, 0.6, 0.4)
    G(x) = vec(Array(MeanFieldHomogenization.Core._green_operator(C₀, x)))
    H = reshape(ForwardDiff.jacobian(x -> vec(ForwardDiff.jacobian(G, x)), r), :, 3, 3)
    Hc(M) = sum(M[p, q] * H[:, p, q] for p in 1:3, q in 1:3)       # M : ∇∇𝔾⁰
    Ma = Diagonal([1.0, 0.36, 0.16]) / 5
    Mb(a) = Diagonal([a^2, 0.64, 0.09]) / 5
    Vb(a) = 4π * a * 0.8 * 0.3 / 3
    T(a) = vec(Array(components(interaction_tensor(ea, Ellipsoid(a, 0.8, 0.3), r, C₀; method = :multipole, order = 2))))
    a = 0.9
    @test T(a) ≈ Vb(a) * (G(r) + Hc(Ma + Mb(a)) / 2) rtol = 1.0e-12
    # d/da: V_b is linear in a, and dM²_b/da = diag(2a, 0, 0)/5.
    dVb = 4π * 0.8 * 0.3 / 3
    dMb = Diagonal([2a, 0.0, 0.0]) / 5
    @test ForwardDiff.derivative(T, a) ≈ dVb * (G(r) + Hc(Ma + Mb(a)) / 2) + Vb(a) * Hc(dMb) / 2 rtol = 1.0e-12
    # d²/da²: V_b'' = 0 and d²M²_b/da² = diag(2, 0, 0)/5.
    d2 = ForwardDiff.derivative(x -> ForwardDiff.derivative(T, x), a)
    @test d2 ≈ dVb * Hc(dMb) + Vb(a) * Hc(Diagonal([2.0, 0.0, 0.0]) / 5) / 2 rtol = 1.0e-12
    # The value of a differentiated evaluation is the evaluation itself.
    @test ForwardDiff.value.(T(ForwardDiff.Dual(a, 1.0))) == T(a)
    # d/dθ of a turned receiver: M²_b = Q D Qᵀ/5 gains off-diagonal
    # derivatives, which enter by the polarization identity. V_b does not
    # depend on θ; dM²_b/dθ comes from the rotation matrix of TensND.
    Db = Diagonal([0.81, 0.64, 0.09])
    Mθ(θ) = (Q = basis_vectors(RotatedBasis(θ, 0.4, 0.2)); Q * Db * Q' / 5)
    Tθ(θ) = vec(Array(components(interaction_tensor(ea, Ellipsoid(0.9, 0.8, 0.3, RotatedBasis(θ, 0.4, 0.2)), r, C₀; method = :multipole, order = 2))))
    θ = 0.7
    @test Tθ(θ) ≈ Vb(0.9) * (G(r) + Hc(Ma + Mθ(θ)) / 2) rtol = 1.0e-12
    @test ForwardDiff.derivative(Tθ, θ) ≈ Vb(0.9) * Hc(ForwardDiff.derivative(Mθ, θ)) / 2 rtol = 1.0e-10
end

@testset "𝕋^{aa} — self term IS the Hill tensor" begin
    # The identity that fixes the sign convention of the whole N-body family:
    # 𝕋^{aa} = +ℙ, positive definite like ℙ itself. Molinari & El Mouden use
    # the opposite sign; the package follows Brisard et al. (2023), Eq. (9).
    for (incl, P₀) in (
            (_ball(1.0), _C3()), (Ellipsoid(1.0, 0.5, 0.25), _C3()),
            (_ball(1.0), _K3()), (_disk(1.0), _C2()), (_disk(1.0), _K2()),
        )
        S = components(self_interaction_tensor(incl, P₀))
        P = components(hill_tensor(incl, P₀))
        @test maximum(abs.(S .- P)) ≈ 0.0 atol = 1.0e-14
    end
end

@testset "Convention — Brisard, Bertin & Legoll (2023), Eq. (26)" begin
    # Their Eq. (26), the infinite-medium influence tensor of two disks in
    # 2D conduction, written for a source disk of radius b at distance r:
    #
    #     Γ^∞_αβ = b²/(2σ₀ r²) (𝟏 - 2 n̂⊗n̂) .
    #
    # The package reproduces it LITERALLY — same sign, same prefactor — which
    # is the sharpest statement that the two share one convention. A flipped
    # kernel fails on every component.
    σ₀ = 2.0
    K₀ = TensISO{2}(σ₀)
    a, b = 0.35, 0.6
    for r in ([5.0, 0.0], [3.0, -4.0], [-2.0, 2.0])
        R = sqrt(r[1]^2 + r[2]^2)
        n̂ = r ./ R
        expected = b^2 / (2 * σ₀ * R^2) * (I - 2 * n̂ * transpose(n̂))
        T = components(interaction_tensor(_disk(a), _disk(b), r, K₀))
        @test maximum(abs, T .- expected) < 1.0e-14 * maximum(abs, expected)
        # Traceless, as their Appendix D requires of the infinite-medium form.
        @test tr(T) ≈ 0.0 atol = ATOL_ZERO
    end
end

@testset "Convention — Brisard, Bertin & Legoll (2023), Eq. (11)" begin
    # Their Eq. (11): the Fourier symbol of the conduction Green operator is
    #
    #     Γ̂₀(k) = k⊗k / (σ₀‖k‖²) ,     POSITIVE semi-definite,
    #
    # and that positivity is the whole reason for this convention: it is what
    # makes the interior average +ℙ rather than -ℙ.
    #
    # In real space the corresponding distribution is
    #
    #     𝔾⁰(x) = (𝟏 - 3n̂⊗n̂)/(4πσ₀r³)  +  𝟏 δ(x)/(3σ₀) ,
    #
    # the first term being the regular kernel this package evaluates and the
    # second the self (delta) part. The two statements checked below pin both
    # halves, and a flipped kernel fails both:
    #
    #   (a) the regular part has the eigenvalue -2/(4πσ₀r³) along n̂ and
    #       +1/(4πσ₀r³) in the perpendicular plane — the sign pattern of
    #       -∇∇(1/4πσ₀r), not its opposite;
    #   (b) its angular average vanishes, so the whole interior average is the
    #       delta part 𝟏/(3σ₀), which is exactly ℙ of a sphere: 𝕋^{aa} = +ℙ.
    σ₀ = 2.0
    K₀ = TensISO{3}(σ₀)
    for x in ([1.0, 0.0, 0.0], [1.0, -2.0, 0.5], [0.0, 0.3, 0.4])
        r = norm(x)
        n̂ = x ./ r
        G = components(green_operator_iso(K₀, x))
        @test (G * n̂) ≈ (-2 / (4π * σ₀ * r^3)) .* n̂ rtol = 1.0e-12
        u = abs(n̂[3]) < 0.9 ? [0.0, 0.0, 1.0] : [1.0, 0.0, 0.0]
        u = u .- (u ⋅ n̂) .* n̂
        u = u ./ norm(u)
        @test (G * u) ≈ (1 / (4π * σ₀ * r^3)) .* u rtol = 1.0e-12
    end
    # (b) angular average of the regular part, on the unit sphere. Gauss-
    #     Legendre in cos θ and the trapezoidal rule in φ make this exact for
    #     the quadratic angular dependence, so the gate can be machine-tight.
    cs, wc = gauss_legendre_nodes(8, -1.0, 1.0)
    nφ = 16
    avg = zeros(3, 3)
    for (c, w) in zip(cs, wc), j in 1:nφ
        φ = 2π * (j - 1) / nφ
        s = sqrt(1 - c^2)
        avg .+= (w * 2π / nφ) .*
            components(green_operator_iso(K₀, [s * cos(φ), s * sin(φ), c]))
    end
    @test maximum(abs.(avg)) < 1.0e-12
    # …hence the interior average is the delta part alone, 𝟏/(3σ₀) = ℙ.
    @test components(self_interaction_tensor(_ball(1.0), K₀)) ≈
        Matrix(I, 3, 3) ./ (3 * σ₀) rtol = 1.0e-12

    # The 2D kernel carries the same pattern; 𝟏 - 2n̂⊗n̂ is the plane form used
    # by Eq. (26) above.
    K2 = TensISO{2}(σ₀)
    x = [3.0, -4.0]
    r = norm(x)
    n̂ = x ./ r
    G2 = components(green_operator_iso(K2, x))
    @test (G2 * n̂) ≈ (-1 / (2π * σ₀ * r^2)) .* n̂ rtol = 1.0e-12
end

@testset "𝕋^{ab} — far-field decay and finite-size correction" begin
    C₀ = _C3()
    # Leading order scales as V_b/R³: doubling R divides the tensor by 8.
    n(R) = maximum(abs.(components(interaction_tensor(_ball(0.1), _ball(0.1), [0.0, 0.0, R], C₀))))
    @test n(40.0) / n(80.0) ≈ 8.0 rtol = 1.0e-3
    # The ρ² correction is what separates two pairs of equal separation and
    # different radii — at fixed b the receiver radius must still matter.
    Γ_small = components(interaction_tensor(_ball(0.2), _ball(1.0), [0.0, 0.0, 5.0], C₀))
    Γ_big = components(interaction_tensor(_ball(1.5), _ball(1.0), [0.0, 0.0, 5.0], C₀))
    @test !isapprox(Γ_small[3, 3, 3, 3], Γ_big[3, 3, 3, 3]; rtol = 1.0e-3)
    # 2D conduction has no such correction: the receiver radius drops out.
    Γ2a = components(interaction_tensor(_disk(0.2), _disk(1.0), [5.0, 0.0], _K2()))
    Γ2b = components(interaction_tensor(_disk(1.5), _disk(1.0), [5.0, 0.0], _K2()))
    @test Γ2a ≈ Γ2b rtol = 1.0e-14
end

@testset "𝕋^{ab} — frame equivariance" begin
    # Rotating the pair rotates the tensor: Γ(Rr) = R⋆Γ(r).
    C₀ = _C3()
    r = [1.0, 2.0, 3.0]
    θ = 0.7
    Rot = [cos(θ) -sin(θ) 0.0; sin(θ) cos(θ) 0.0; 0.0 0.0 1.0]
    A = components(interaction_tensor(_ball(1.0), _ball(0.8), r, C₀))
    B = components(interaction_tensor(_ball(1.0), _ball(0.8), Rot * r, C₀))
    RA = [
        sum(
            Rot[i, p] * Rot[j, q] * Rot[k, s] * Rot[l, t] * A[p, q, s, t]
                for p in 1:3, q in 1:3, s in 1:3, t in 1:3
        ) for i in 1:3, j in 1:3, k in 1:3, l in 1:3
    ]
    @test maximum(abs, B .- RA) < 1.0e-12 * maximum(abs, A)
end

@testset "𝕋^{ab} — asymmetric case: unequal radii, off-axis" begin
    # A symmetric configuration can hide an index or an axis mistake; this one
    # cannot.  Note that 𝕋^{ab} ≠ 𝕋^{ba} in general — only the *moment* form
    # V_a 𝕋^{ab} is symmetric under the exchange of the two inclusions.
    C₀ = _C3()
    a, b = 1.3, 0.4
    r = [2.0, -3.0, 4.5]
    Γab = components(interaction_tensor(_ball(a), _ball(b), r, C₀))
    Γba = components(interaction_tensor(_ball(b), _ball(a), -r, C₀))
    V_a, V_b = 4π * a^3 / 3, 4π * b^3 / 3
    @test maximum(abs.(V_a .* Γab .- V_b .* Γba)) < 1.0e-12 * maximum(abs.(V_a .* Γab))
    @test !isapprox(Γab, Γba; rtol = 1.0e-6)
    Q = components(interaction_tensor(_ball(a), _ball(b), r, C₀; method = :quadrature, nodes = (10, 10, 20)))
    @test maximum(abs.(Γab .- Q)) < RTOL_QUAD * maximum(abs.(Γab))
end

@testset "𝕋^{ab} — the quadrature oracle differentiates through a radius" begin
    # The node generator forced Float64, so a dual semi-axis threw. The
    # derivative with respect to the radius of the second ball is checked
    # against the one of the closed form.
    C₀ = _C3()
    r = [2.0, -3.0, 4.5]
    T(b, method; kw...) = components(interaction_tensor(_ball(1.3), _ball(b), r, C₀; method, kw...))
    dQ = ForwardDiff.derivative(b -> T(b, :quadrature; nodes = (10, 10, 20)), 0.4)
    dΓ = ForwardDiff.derivative(b -> T(b, :auto), 0.4)          # the closed form
    @test maximum(abs.(dQ .- dΓ)) < RTOL_QUAD * maximum(abs.(dΓ))
end

@testset "𝕋^{ab} — error paths" begin
    C₀ = _C3()
    # Overlapping regions
    @test_throws ArgumentError interaction_tensor(_ball(1.0), _ball(1.0), [0.0, 0.0, 1.5], C₀)
    # An anisotropic reference of the plane is accepted: an isotropic stiffness
    # typed as a general tensor gives the expansion of the isotropic reference.
    C2iso = TensISO{2}(3.0, 2.0)
    C2aniso = Tens(components(C2iso))
    @test components(interaction_tensor(_disk(1.0), _disk(1.0), [5.0, 0.0], C2aniso)) ≈
        components(interaction_tensor(_disk(1.0), _disk(1.0), [5.0, 0.0], C2iso; method = :multipole)) rtol = 1.0e-9
    # Non-spherical geometry forced onto the closed-form kernel
    @test_throws ArgumentError interaction_tensor(
        Ellipsoid(1.0, 0.5, 0.25), _ball(1.0), [0.0, 0.0, 5.0], C₀; method = :analytical
    )
    # Unsupported multipole order
    @test_throws ArgumentError interaction_tensor(
        _ball(1.0), _ball(1.0), [0.0, 0.0, 5.0], C₀; method = :multipole, order = 1
    )
end

@testset "𝕋^{ab} — ForwardDiff" begin
    C₀ = _C3()
    fR = R -> components(interaction_tensor(_ball(1.0), _ball(1.0), [0.0, 0.0, R], C₀))[3, 3, 3, 3]
    @test ForwardDiff.derivative(fR, 5.0) ≈ (fR(5.0 + 1.0e-6) - fR(5.0 - 1.0e-6)) / 2.0e-6 rtol = 1.0e-6

    fμ = μ -> components(
        interaction_tensor(_ball(1.0), _ball(1.0), [0.0, 0.0, 5.0], TensISO{3}(3.0, 2μ))
    )[3, 3, 3, 3]
    @test ForwardDiff.derivative(fμ, 1.0) ≈ (fμ(1.0 + 1.0e-6) - fμ(1.0 - 1.0e-6)) / 2.0e-6 rtol = 1.0e-6

    # Radii too — this is what a sensitivity to a particle size goes through.
    fa = a -> components(interaction_tensor(_ball(a), _ball(1.0), [0.0, 0.0, 5.0], C₀))[3, 3, 3, 3]
    @test ForwardDiff.derivative(fa, 0.8) ≈ (fa(0.8 + 1.0e-6) - fa(0.8 - 1.0e-6)) / 2.0e-6 rtol = 1.0e-6
end

@testset "Periodic images — spherical cutoff" begin
    # `periodic_images` must enumerate a BALL of images, not a box: the
    # convergence proof of Molinari & El Mouden (1996), App. B, relies on it.
    imgs = periodic_images([0.0, 0.0, 0.0], 1.0, 2.5; skip_self = true)
    @test all(norm(x) ≤ 2.5 + 1.0e-12 for x in imgs)
    @test all(norm(x) > 0 for x in imgs)
    # A simple cubic lattice of unit spacing has 6 nearest neighbors at 1.0,
    # 12 at √2 and 8 at √3 — 26 images within a radius of 1.8.
    close = periodic_images([0.0, 0.0, 0.0], 1.0, 1.8; skip_self = true)
    @test length(close) == 26
    # An empty cutoff yields no image at all (the cluster is the receiver).
    @test isempty(periodic_images([0.0, 0.0, 0.0], 1.0, 0.5; skip_self = true))
end

@testset "Lattice sum — cubic symmetry of the accumulated tensor" begin
    # Summed over a simple cubic lattice, Γ̄ must have cubic symmetry: the
    # three axial components coincide, and the isotropic part still vanishes.
    C₀ = _C3()
    Γ̄ = lattice_interaction_tensor(_ball(0.3), _ball(0.3), [0.0, 0.0, 0.0], C₀, 1.0, 3.0)
    A = components(Γ̄)
    @test A[1, 1, 1, 1] ≈ A[2, 2, 2, 2] rtol = 1.0e-12
    @test A[1, 1, 1, 1] ≈ A[3, 3, 3, 3] rtol = 1.0e-12
    @test A[1, 1, 2, 2] ≈ A[2, 2, 3, 3] rtol = 1.0e-12
    @test 𝟏 ⊡ Γ̄ ⊡ 𝟏 ≈ 0.0 atol = ATOL_ZERO        # Γ̄ᵢᵢⱼⱼ
    @test Γ̄ ⊙ 𝕀 ≈ 0.0 atol = ATOL_ZERO            # Γ̄ᵢⱼᵢⱼ
    # No image inside the cutoff ⇒ exactly zero.
    Γ0 = lattice_interaction_tensor(_ball(0.3), _ball(0.3), [0.0, 0.0, 0.0], C₀, 1.0, 0.5)
    @test maximum(abs.(components(Γ0))) ≈ 0.0 atol = ATOL_ZERO
end


@testset "𝕋^{ab} — anisotropic reference (3D)" begin
    # Since `Core/green_aniso.jl` landed, an anisotropic reference is a
    # supported case rather than an error.
    #
    # Cost note: the quadrature oracle calls the anisotropic Green operator at
    # every node pair, and that operator is ~500x dearer than the isotropic
    # closed form. The node counts below are therefore deliberately small — the
    # pairs are well separated, so the integrand is smooth and a coarse rule is
    # still far more accurate than the multipole truncation being tested.
    ia, ib = _ball(1.0), _ball(0.8)
    C₀ = _C3()

    # (a) Isotropic values, generic type: the Barnett route must land back on
    #     the closed form. This is the sharpest check of the whole anisotropic
    #     chain, since the closed form is independently validated — and it is
    #     cheap, needing no quadrature at all.
    for r in ([1.0, 2.0, 3.0], [0.0, 0.0, 6.0])
        A = components(interaction_tensor(ia, ib, r, C₀))
        B = components(interaction_tensor(ia, ib, r, Tens(components(C₀))))
        @test maximum(abs.(A .- B)) < 1.0e-10 * maximum(abs.(A))
    end

    # (b) A genuinely anisotropic (cubic) reference against the quadrature.
    #     The multipole truncation is O((size/separation)^4), so the agreement
    #     must improve at that rate as the pair separates.
    arr = collect(components(C₀))
    for (i, j) in ((1, 2), (1, 3), (2, 3)), idx in (
                (i, j, i, j), (j, i, i, j), (i, j, j, i), (j, i, j, i),
            )
        arr[idx...] = 1.4
    end
    Ccub = Tens(arr)
    runs = map((6.0, 12.0)) do R
        r = [0.0, 0.0, R]
        𝕄 = interaction_tensor(ia, ib, r, Ccub)
        ℚ = interaction_tensor(ia, ib, r, Ccub; method = :quadrature, nodes = (4, 4, 8))
        (err = maximum(abs, canonical_components(𝕄 - ℚ)) / maximum(abs, canonical_components(ℚ)), ℚ = ℚ)
    end
    errs = getproperty.(runs, :err)
    @test errs[2] < errs[1]
    @test errs[end] < 1.0e-3

    # (c) With an anisotropic reference the isotropic part does NOT vanish —
    #     that invariant is specific to an isotropic Green operator. The
    #     quadrature value from (b) confirms it independently of the multipole.
    ℚ = runs[end].ℚ
    @test abs(𝟏 ⊡ ℚ ⊡ 𝟏) > 1.0e-3 * maximum(abs, canonical_components(ℚ))

    # (d) Conduction with an anisotropic conductivity. Cheap: the anisotropic
    #     conduction Green operator is a closed form, not a quadrature.
    Kan = Tens([3.0 0.4 0.1; 0.4 2.0 -0.2; 0.1 -0.2 1.5])
    r = [0.0, 0.0, 8.0]
    M = components(interaction_tensor(ia, ib, r, Kan))
    Qk = components(interaction_tensor(ia, ib, r, Kan; method = :quadrature, nodes = (6, 6, 12)))
    @test maximum(abs.(M .- Qk)) < 1.0e-3 * maximum(abs.(Qk))
end
