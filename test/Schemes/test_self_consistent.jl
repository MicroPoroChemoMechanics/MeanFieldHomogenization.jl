# =============================================================================
#  test_self_consistent.jl — SelfConsistent + AsymmetricSelfConsistent.
#
#  Coverage:
#   1. Single-phase RVE returns the matrix property exactly.
#   2. Iso 2-phase composite : SC bracketed by Voigt/Reuss.
#   3. SC fixed-point self-consistency : `step(C_eff) ≈ C_eff` to abstol.
#   4. ASC ≡ SC when the matrix is the soft phase (stiffness-form path).
#   5. ASC handles inclusion-soft RVE through the compliance-form path.
#   6. Conductivity (`property = :K`) — same recipes via gradient_gradient_concentration.
#   7. ForwardDiff sensitivity through the volume fraction; the derivatives
#      converge with the values, from any start.
#   8. NewtonDefault (built-in, dependency-free) agrees with AndersonDefault.
#   9. Symbol shortcuts.
#  10. ASC compliance branch: `⟨C:A⟩` of an ANISOTROPIC phase under an
#      isotropic orientation average — the average does not commute with the
#      tensor product, so the result must come back isotropic and
#      major-symmetric.
#  11. ASC ≡ SC only when every phase shares one Hill tensor (`Σ f_r A_r = 𝟙`);
#      equal-but-oblate shapes agree, unequal shapes differ by percents.
#      Item 4's agreement is a consequence of this, not of the branch taken.
#
#  NonlinearSolve.jl-backed algorithms (NewtonRaphson, TrustRegion, …)
#  and AutoNonlinear are covered separately in
#  `test_self_consistent_nls.jl`.
# =============================================================================

using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff

const ATOL_SC = 1.0e-9
const RTOL_SC = 1.0e-8

@testset "SelfConsistent — sanity (single-phase)" begin
    C_m = TensISO{3}(30.0, 10.0)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_m); fraction = :rest)
    @test homogenize(rve, SelfConsistent()) ≈ C_m
    @test homogenize(rve, AsymmetricSelfConsistent()) ≈ C_m
end

@testset "SelfConsistent — bracketed by Voigt/Reuss" begin
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0));
        fraction = 0.3
    )

    Vv = components(homogenize(rve, Voigt()))[1, 1, 1, 1]
    Vr = components(homogenize(rve, Reuss()))[1, 1, 1, 1]
    Vsc = components(homogenize(rve, SelfConsistent()))[1, 1, 1, 1]
    @test Vr - RTOL_SC * abs(Vr) ≤ Vsc ≤ Vv + RTOL_SC * abs(Vv)
end

@testset "SelfConsistent — fixed-point self-consistency" begin
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0));
        fraction = 0.3
    )
    C_eff = homogenize(rve, SelfConsistent(; abstol = 1.0e-12, maxiters = 200))
    # Verify : one more SC step on C_eff itself should return ≈ C_eff
    step_once = MeanFieldHomogenization.Schemes._sc_step(rve, C_eff, :C)
    @test maximum(abs, canonical_components(step_once - C_eff)) < 1.0e-9
end

@testset "AsymmetricSelfConsistent — matches SC when matrix is soft" begin
    # ASC ≡ SC here because BOTH phases are spheres, i.e. share one Hill
    # tensor — not because the stiffness form was selected. See the testset
    # "ASC ≡ SC iff every phase shares one Hill tensor" below.
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0));
        fraction = 0.3
    )
    @test homogenize(rve, AsymmetricSelfConsistent()) ≈
        homogenize(rve, SelfConsistent())
end

@testset "AsymmetricSelfConsistent — uses compliance form when matrix is stiff" begin
    # Soft inclusion in stiff matrix → ASC switches to compliance-form
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(3.0, 1.0));
        fraction = 0.3
    )
    C_asc = homogenize(rve, AsymmetricSelfConsistent())
    # Bracketed by Voigt/Reuss
    Vv = components(homogenize(rve, Voigt()))[1, 1, 1, 1]
    Vr = components(homogenize(rve, Reuss()))[1, 1, 1, 1]
    Va = components(C_asc)[1, 1, 1, 1]
    @test Vr - RTOL_SC * abs(Vr) ≤ Va ≤ Vv + RTOL_SC * abs(Vv)
end

@testset "SelfConsistent — conductivity" begin
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:K => TensISO{3}(2.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:K => TensISO{3}(8.0));
        fraction = 0.3
    )
    Kv = components(homogenize(rve, Voigt(); property = :K))[1, 1]
    Kr = components(homogenize(rve, Reuss(); property = :K))[1, 1]
    Ksc = components(homogenize(rve, SelfConsistent(); property = :K))[1, 1]
    @test Kr - RTOL_SC * abs(Kr) ≤ Ksc ≤ Kv + RTOL_SC * abs(Kv)
end

@testset "SelfConsistent — ForwardDiff sensitivity to f" begin
    f_sc(f) = begin
        DT = typeof(f)
        rve = RVE(; T = DT)
        add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
        add_phase!(
            rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0));
            fraction = f
        )
        components(homogenize(rve, SelfConsistent()))[1, 1, 1, 1]
    end
    df = ForwardDiff.derivative(f_sc, 0.3)
    @test isfinite(df)
    @test df > 0
end

@testset "SelfConsistent — derivatives converge with the values" begin
    # The derivatives are iterated along with the values and converge one step
    # behind. Started from the solution itself (`init`), the value has
    # converged at the first step while the derivatives have not moved: the
    # derivative came out 2 % off with AndersonDefault and zero with
    # NewtonDefault, and from a cold start NewtonDefault's was 6e-8 off.
    # Reference: NewtonDefault from the default start.
    function rve_f(f)
        r = RVE(; T = typeof(f))
        add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
        add_phase!(r, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0)); fraction = f)
        return r
    end
    C11(f, alg; init = nothing) = components(homogenize(rve_f(f), SelfConsistent(; algorithm = alg, init)))[1, 1, 1, 1]
    f0 = 0.3
    d_ref = ForwardDiff.derivative(f -> C11(f, NewtonDefault()), f0)
    d2_ref = ForwardDiff.derivative(g -> ForwardDiff.derivative(f -> C11(f, NewtonDefault()), g), f0)
    for alg in (AndersonDefault(), NewtonDefault())
        C_star = homogenize(rve_f(f0), SelfConsistent(; algorithm = alg))
        @test ForwardDiff.derivative(f -> C11(f, alg), f0) ≈ d_ref rtol = 1.0e-9
        @test ForwardDiff.derivative(f -> C11(f, alg; init = C_star), f0) ≈ d_ref rtol = 1.0e-9
        @test ForwardDiff.derivative(g -> ForwardDiff.derivative(f -> C11(f, alg; init = C_star), g), f0) ≈ d2_ref rtol = 1.0e-9
    end
end

@testset "SelfConsistent — NewtonDefault works out of the box" begin
    # Since v0.7.0 ForwardDiff is a strong dependency and the built-in
    # `NewtonDefault` SC solver ships with the package — quadratic
    # convergence on iso / TI / ortho canonical components.
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0));
        fraction = 0.3
    )
    C_anderson = homogenize(rve, SelfConsistent(; algorithm = AndersonDefault()))
    C_newton = homogenize(rve, SelfConsistent(; algorithm = NewtonDefault()))
    @test isapprox(C_anderson, C_newton; atol = 1.0e-6, rtol = 1.0e-6)
end

@testset "SelfConsistent — NewtonDefault ForwardDiff sensitivity (non-matrix phase)" begin
    # Regression test: a `Float64` seed can meet `Dual` phase properties
    # while `step(x0)` promotes to `Dual` internally, whenever the
    # differentiated parameter lives on a phase OTHER than the one `x0`
    # is built from (an inclusion modulus, or any volume fraction). This
    # used to crash `_solve_sc(::NewtonDefault, …)` (`Tref` was derived
    # from `eltype(p0)` alone); it must now match a central finite
    # difference for every such parameter.
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0));
        fraction = 0.3
    )
    idxC = C -> components(C)[1, 1, 1, 1]

    d_incl_modulus = derivative(
        rve, SelfConsistent(; algorithm = NewtonDefault()),
        property(:I, :C, :α); indexer = idxC
    )
    d_fraction = derivative(
        rve, SelfConsistent(; algorithm = NewtonDefault()),
        amount(:I); indexer = idxC
    )

    function f_modulus(K_I)
        r = RVE()
        add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
        add_phase!(r, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(K_I, 20.0)); fraction = 0.3)
        return idxC(homogenize(r, SelfConsistent(; algorithm = NewtonDefault())))
    end
    function f_fraction(f)
        r = RVE()
        add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
        add_phase!(r, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0)); fraction = f)
        return idxC(homogenize(r, SelfConsistent(; algorithm = NewtonDefault())))
    end
    h = 1.0e-5
    d_fd_modulus = (f_modulus(60.0 + h) - f_modulus(60.0 - h)) / (2h)
    d_fd_fraction = (f_fraction(0.3 + h) - f_fraction(0.3 - h)) / (2h)

    @test isapprox(d_incl_modulus, d_fd_modulus; rtol = 1.0e-5)
    @test isapprox(d_fraction, d_fd_fraction; rtol = 1.0e-5)
end

@testset "SelfConsistent / ASC — Symbol shortcuts" begin
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
    add_phase!(
        rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(60.0, 20.0));
        fraction = 0.3
    )
    @test homogenize(rve, :sc) ≈ homogenize(rve, SelfConsistent())
    @test homogenize(rve, :SC) ≈ homogenize(rve, SelfConsistent())
    @test homogenize(rve, :self_consistent) ≈ homogenize(rve, SelfConsistent())
    @test homogenize(rve, :asc) ≈ homogenize(rve, AsymmetricSelfConsistent())
end

# =============================================================================
#  The orientation average does NOT commute with the tensor product, so
#  `⟨C:A⟩` has to be built from the RAW concentration tensor and averaged
#  afterwards. The ASC compliance branch used to assemble it as
#  `C_i ⊡ ⟨A⟩` — the raw (anisotropic) phase stiffness times the
#  already-averaged concentration — which is a different tensor unless `C_i`
#  is isotropic. An iso-symmetrized phase then came back transversely
#  isotropic instead of isotropic, and not even major-symmetric.
#
#  The conjunction is what makes it rare: an ANISOTROPIC phase property AND
#  `symmetrize` on AND the compliance branch. The `_asc_use_stiffness`
#  assertion is load-bearing — without it the RVE could drift to the
#  stiffness branch and stop covering the bug silently.
# =============================================================================
@testset "ASC — iso orientation average of an anisotropic phase" begin
    C_m = TensISO{3}(3 * 1.0, 2 * 0.4)            # soft isotropic matrix
    # A transversely isotropic aggregate from engineering constants, aligned
    # with e₃ in its own frame. Built this way it is stored as the 5-component
    # (major-symmetric) flavor, so any asymmetry downstream was created by the
    # scheme rather than inherited from the input.
    C_i = TensND.ti_from_constants(2.0, 1.0, 0.25, 0.2, 0.45, (0.0, 0.0, 1.0); form = :engineering)
    @test C_i isa TensND.TensTI{4, Float64, 5}

    function build(sym)
        rve = RVE()
        add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_m); fraction = :rest)
        add_phase!(
            rve, :agg, Ellipsoid(1.0), Dict(:C => C_i);
            fraction = 0.3, symmetrize = sym
        )
        return rve
    end

    # The branch this test exists to cover.
    @test MeanFieldHomogenization.Schemes._asc_use_stiffness(build(:iso), :C, :M) == false

    tol = (abstol = 1.0e-13, maxiters = 600)
    C_asc = homogenize(build(:iso), AsymmetricSelfConsistent(; tol...), :C)
    C_sc = homogenize(build(:iso), SelfConsistent(; tol...), :C)

    # Averaging over all orientations of the aggregate leaves nothing
    # anisotropic behind.
    @test C_asc isa TensND.TensISO
    # …and the result is an admissible stiffness.
    KM = collect(TensND.mandel(C_asc))
    @test maximum(abs, KM - KM') / maximum(abs, KM) < 1.0e-12
    # Both formulations share one fixed point; only the dynamics differ.
    @test k_mu(C_asc)[1] ≈ k_mu(C_sc)[1] rtol = 1.0e-8
    @test k_mu(C_asc)[2] ≈ k_mu(C_sc)[2] rtol = 1.0e-8

    # Control: with nothing to average, the aggregate's own anisotropy must
    # survive — the fix must not isotropize unconditionally.
    C_raw = homogenize(build(:none), AsymmetricSelfConsistent(; tol...), :C)
    @test !(C_raw isa TensND.TensISO)
    @test C_raw isa TensND.TensTI
end

# =============================================================================
#  ASC and SC are two SCHEMES, not two solvers for one answer. Their fixed
#  points coincide exactly when `Σ_r f_r A_r = 𝟙`, which "every phase shares
#  one Hill tensor" guarantees (derivation atop src/Schemes/self_consistent.jl).
#  Sphericity is only the usual such case — what matters is that the shapes be
#  EQUAL, not that they be spheres. The code used to claim the fixed points
#  always coincide.
# =============================================================================
@testset "ASC ≡ SC iff every phase shares one Hill tensor" begin
    C_m, C_i = TensISO{3}(3 * 1.0, 2 * 0.4), TensISO{3}(3 * 8.0, 2 * 3.0)
    tol = (abstol = 1.0e-13, maxiters = 800)

    function build(mshape, ishape; sym = :none)
        r = RVE()
        add_phase!(r, :M, mshape, Dict(:C => C_m); fraction = :rest)
        add_phase!(r, :I, ishape, Dict(:C => C_i); fraction = 0.3, symmetrize = sym)
        return r
    end

    # `Σ_r f_r A_r`, matrix INCLUDED — the quantity the equivalence turns on.
    function sum_fA(rve, C)
        tot = zero(C)
        for name in keys(rve.phases)
            # One accessor for every phase: the closure has already resolved
            # the complement, so no phase needs a case of its own.
            f = volume_fraction(rve, name)
            tot += f * MeanFieldHomogenization.Schemes._phase_dilute_concentration(rve, name, :C, C)
        end
        return tot
    end
    dev_I(T) = maximum(abs, collect(TensND.mandel(T)) - Matrix{Float64}(I, 6, 6))

    @testset "equal shapes — spheres" begin
        rve = build(Ellipsoid(1.0), Ellipsoid(1.0))
        C_sc = homogenize(rve, SelfConsistent(; tol...), :C)
        @test dev_I(sum_fA(rve, C_sc)) < 1.0e-7
        @test homogenize(rve, AsymmetricSelfConsistent(; tol...), :C) ≈ C_sc rtol = 1.0e-6
    end

    @testset "equal shapes — both strongly oblate, so NOT about sphericity" begin
        for ω in (0.2, 0.05)
            rve = build(Spheroid(ω), Spheroid(ω))
            C_sc = homogenize(rve, SelfConsistent(; tol...), :C)
            @test dev_I(sum_fA(rve, C_sc)) < 1.0e-7
            @test homogenize(rve, AsymmetricSelfConsistent(; tol...), :C) ≈ C_sc rtol = 1.0e-6
        end
    end

    @testset "unequal shapes disagree, and the gap tracks ‖Σ f A − 𝟙‖" begin
        gaps, devs = Float64[], Float64[]
        for ω in (0.2, 0.05)
            rve = build(Ellipsoid(1.0), Spheroid(ω); sym = :iso)
            C_sc = homogenize(rve, SelfConsistent(; tol...), :C)
            C_asc = homogenize(rve, AsymmetricSelfConsistent(; tol...), :C)
            push!(devs, dev_I(sum_fA(rve, C_sc)))
            push!(gaps, abs(k_mu(C_asc)[1] - k_mu(C_sc)[1]) / k_mu(C_sc)[1])
        end
        # Percent-level: genuinely different effective media, not solver noise.
        @test all(>(1.0e-2), gaps)
        @test all(>(1.0e-2), devs)
        # Flatter inclusion → identity further from 𝟙 → wider gap.
        @test devs[2] > devs[1]
        @test gaps[2] > gaps[1]
    end
end

@testset "SelfConsistent — select_best tracks the best iterate, on every solver" begin
    # `select_best` returns the smallest-residual iterate seen rather than the
    # last one. It is a Picard notion, but `NewtonDefault` implements it too and
    # nothing exercised that pair: the branch was reachable and untested, and a
    # caller may legitimately write it.
    C_s = iso_stiffness(30.0, 20.0)
    C_w = iso_stiffness(1.0e-6, 1.0e-6)
    rve = RVE()
    add_phase!(rve, :S, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
    add_phase!(rve, :P, Ellipsoid(1.0), Dict(:C => C_w); fraction = 0.3)

    ref = homogenize(rve, SelfConsistent(; abstol = 0.0, reltol = 1.0e-14, maxiters = 5_000), :C)
    for algo in (AndersonDefault(), NewtonDefault())
        # Converged: best and last iterate agree with the reference.
        C = homogenize(
            rve, SelfConsistent(; algorithm = algo, select_best = true, maxiters = 200), :C
        )
        @test k_mu(C)[1] ≈ k_mu(ref)[1] rtol = 1.0e-6

        # Cut short on purpose: the loop cannot converge, so the returned value
        # is the best iterate rather than whatever the last step happened to be.
        C_short = homogenize(
            rve, SelfConsistent(;
                algorithm = algo, abstol = 0.0, reltol = 1.0e-14,
                maxiters = 3, select_best = true
            ), :C
        )
        @test all(isfinite, components(C_short))
        @test k_mu(C_short)[1] > 0
    end
end

@testset "SelfConsistent — the isometric parametrization, every class" begin
    # `abstol` bounds the Frobenius norm of the tensor for every solver, and
    # what converts one into the other is the weight vector below. The identity
    # holds only if the class basis is orthogonal, which the code checks rather
    # than assumes — so both halves of that contract are pinned here.
    S = MeanFieldHomogenization.Schemes

    C_iso = iso_stiffness(30.0, 20.0)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_iso); fraction = :rest)
    add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 0.2), Dict(:C => iso_stiffness(120.0, 80.0)); fraction = 0.2)
    C_ti = homogenize(rve, MoriTanaka(), :C)

    for T in (C_iso, C_ti)
        w = S._sc_param_weights(T)
        L = length(TensND.coefficients(T))
        @test length(w) == L
        @test all(>(0), w)
        # ‖w ⊙ p‖₂ == ‖rebuild(p)‖_F, on a vector aligned with no single axis.
        q = Float64[1 / (i + 1) for i in 1:L]
        @test norm(q .* w) ≈ norm(TensND.rebuild(T, q)) rtol = 1.0e-12
    end

    # The deviatoric basis tensor is not a unit tensor: an isotropic stiffness
    # weights (α, β) by (1, √5). This is the whole reason the plain Euclidean
    # norm of the components understated the tensor norm.
    w_iso = S._sc_param_weights(C_iso)
    @test w_iso[1] ≈ 1.0 rtol = 1.0e-12
    @test w_iso[2] ≈ sqrt(5) rtol = 1.0e-12

    # Every class with a parameter vector has an orthogonal basis: the weights
    # are √2 off the diagonal pairs, 2 on the orthotropic shears, √3 for the
    # cubic hydrostatic projector.
    F = RotatedBasis(0.3, 1.2, -0.4)
    @test S._sc_param_weights(TensND.TensOrtho(9.0, 8.0, 7.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, F)) ≈
        [1, 1, 1, √2, √2, √2, 2, 2, 2]
    @test S._sc_param_weights(TensND.TensCubic(9.0, 4.0, 3.0, F)) ≈ [1, √2, √3]
    @test S._sc_param_weights(TensND.TensTI{2}(1.0, 2.0, 0.5, (0.36, 0.48, 0.8))) ≈ [√2, 1, √2]

    # A prototype carrying dual numbers, its axis included, keeps the isometric
    # weights of its value: the probes are written in its element type. They
    # were rebuilt in Float64, which a dual axis does not convert to, and the
    # caught error fell back to unit weights.
    D = ForwardDiff.Dual{:sc_w}(1.0, 1.0)
    C_dual = TensND.TensTI{4, typeof(D), length(TensND.coefficients(C_ti))}(
        map(x -> D * x, TensND.coefficients(C_ti)), map(x -> D * x, TensND.axis(C_ti))
    )
    @test S._sc_param_weights(C_dual) ≈ S._sc_param_weights(C_ti) rtol = 1.0e-12
end

@testset "AsymmetricSelfConsistent — insulating cracks in conduction" begin
    # The compliance form at order 2 skipped the crack phases: their
    # resistivity was never added, and the conductivity came out as if the
    # cracks were not there, while order 4 added them. With insulating penny
    # cracks of density ε oriented at random, the scheme reads
    # R = R_m + (8/9) ε R, hence k = k_m (1 − 8ε/9).
    k_m = 2.0
    for ε in (0.05, 0.1)
        rve = RVE()
        add_phase!(rve, :M, Ellipsoid(1.0), Dict(:K => TensISO{3}(k_m)); fraction = :rest)
        add_phase!(rve, :F, PennyCrack(1.0), Dict(:K => TensISO{3}(k_m)); density = ε, symmetrize = :iso)
        K = homogenize(rve, AsymmetricSelfConsistent(); property = :K)
        @test components(K)[1, 1] ≈ k_m * (1 - 8ε / 9) rtol = 1.0e-7
    end
end

@testset "SC — a transversely isotropic estimate keeps its class" begin
    # Products of TI tensors land in the six- or eight-parameter form; rebuilt
    # as a generic tensor, the estimate lost its class and the Hill tensor of a
    # coaxial spheroid went through a cubature at every iterate (4 ms against
    # 46 µs). Projected within the class, it keeps the closed form.
    canon = P -> TensND.components(TensND.canonical(P))
    C₀ = TensISO{3}(3 * 30.0, 2 * 18.0)
    C₁ = TensISO{3}(3 * 70.0, 2 * 40.0)
    for shape in (Ellipsoid(3.0, 1.0, 1.0), Ellipsoid(1.0, 1.0, 0.3), Ellipsoid(3.0, 1.0, 1.0; euler_angles = (0.3, 0.7, 0.0)))
        rve = RVE()
        add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C₀); fraction = :rest)
        add_phase!(rve, :I, shape, Dict(:C => C₁); fraction = 0.3)
        MeanFieldHomogenization.Core.reset_counters!()
        x = homogenize(rve, SelfConsistent())
        @test x isa TensND.TensTI{4, Float64, 5}
        @test MeanFieldHomogenization.Core.read_counters().quadgk_outer == 0
        x_cub = homogenize(rve, SelfConsistent(); method = :nestedquadgk, abstol = 1.0e-13, reltol = 1.0e-12)
        @test maximum(abs, canon(x) .- canon(x_cub)) / maximum(abs, canon(x_cub)) < 1.0e-8
    end
end

@testset "SC — the positive-definite guard reads eigenvalues, not couplings" begin
    S = MeanFieldHomogenization.Schemes
    ε = 1.0e-3
    n = (0.0, 0.0, 1.0)
    # Reference: the spectrum of the full Kelvin-Mandel matrix. The guard must
    # raise the eigenvalues below ε to ε and keep every eigenvector.
    sym(M) = (M + M') / 2
    function check_clamped(x)
        y = S._sc_pd_guard_apply(x, ε)
        Mx, My = sym(mandel(x)), sym(mandel(y))
        λ, V = eigen(Symmetric(Mx))
        @test any(<(ε), λ)
        @test My ≈ V * Diagonal(max.(λ, ε)) * V' atol = 1.0e-12
        # The antisymmetric part, which stores no energy, is left alone.
        @test mandel(y) - My ≈ mandel(x) - Mx atol = 1.0e-12
        return y
    end

    # Positive definite, with a negative coupling: untouched.
    ti = TensTI{4}(20.0, 30.0, -6.0, 9.0, 12.0, n)
    @test isposdef(Symmetric(mandel(ti)))
    @test S._sc_pd_guard_apply(ti, ε) === ti
    ortho = TensOrtho(20.0, 25.0, 30.0, -4.0, 0.0, 3.0, 6.0, 7.0, 8.0, TensND.CanonicalBasis{3, Float64}())
    @test S._sc_pd_guard_apply(ortho, ε) === ortho

    # Not positive definite: one eigenvalue clamped, its eigenvector kept.
    y = check_clamped(TensTI{4}(20.0, 30.0, -40.0, 9.0, 12.0, n))
    @test y isa TensND.TensTI{4, Float64, 5}
    check_clamped(TensTI{4}(20.0, 30.0, -40.0, -30.0, 9.0, -1.0, n))
    check_clamped(TensTI{4}(20.0, 30.0, -40.0, -30.0, 9.0, 12.0, 0.7, -0.4, n))
    check_clamped(TensOrtho(20.0, 25.0, 30.0, -30.0, 0.0, 3.0, 6.0, -7.0, 8.0, TensND.CanonicalBasis{3, Float64}()))
    # Without major symmetry (C₂₁, C₃₁, C₃₂ last), in a rotated frame: the
    # symmetric part of the normal block is guarded, its skew part kept.
    R = TensND.RotatedBasis(0.3, 0.5, 0.2)
    ortho12 = TensOrtho(20.0, 25.0, 30.0, -4.0, 1.0, 3.0, 6.0, 7.0, 8.0, -2.0, 0.5, 2.0, R)
    @test ortho12 isa TensND.TensOrtho{4, 3, Float64, 12}
    @test isposdef(Symmetric(sym(mandel(ortho12))))
    @test S._sc_pd_guard_apply(ortho12, ε) === ortho12
    y12 = check_clamped(TensOrtho(20.0, 25.0, 30.0, -34.0, 1.0, 3.0, 6.0, -7.0, 8.0, -26.0, 0.5, 2.0, R))
    @test y12 isa TensND.TensOrtho{4, 3, Float64, 12}
    # Order 2, diagonal in its frame: its coefficients are its eigenvalues.
    o2 = S._sc_pd_guard_apply(TensND.TensOrtho{2}(-1.0, 2.0, 3.0, R), ε)
    @test TensND.coefficients(o2) == (ε, 2.0, 3.0)
    @test TensND.frame(o2) == R
    check_clamped(TensISO{3}(-3.0, 2.0))
    check_clamped(TensND.cubic_from_constants(10.0, 12.0, 2.0, TensND.CanonicalBasis{3, Float64}()))
    t2 = S._sc_pd_guard_apply(TensTI{2}(-1.0, 2.0, 0.5, n), ε)
    @test TensND.coefficients(t2) == (ε, 2.0, 0.5)

    # Only the clamped coefficient changes: the other keeps its imaginary part
    # and its derivative.
    @test TensND.coefficients(S._sc_pd_guard_apply(TensISO{3}(-1.0 + 0.5im, 2.0 + 0.3im), ε)) == (ε + 0im, 2.0 + 0.3im)
    d = ForwardDiff.Dual(2.0, 1.0)
    iso_d = @inferred S._sc_pd_guard_apply(TensISO{3}(-one(d), d), ε)
    @test TensND.coefficients(iso_d)[2] === d
    @inferred S._sc_pd_guard_apply(TensTI{4}(d, 30.0, -40.0, 9.0, 12.0, n), ε)

    # A class without that structure is passed through.
    gen = TensND.generic_tens(TensISO{3}(-3.0, 2.0))
    @test S._sc_pd_guard_apply(gen, ε) === gen

    # Auxetic phases (λ < 0) around aligned spheroids: the estimate is TI with a
    # negative Walpole coupling. The guard used to clamp it at every iterate,
    # and the returned tensor missed the SC condition by 1e-3 (Picard) or 1
    # (Newton). The condition is checked here by one pass of the scheme,
    # without the guard.
    iso(E, ν) = TensISO{3}(E / (1 - 2ν), E / (1 + ν))
    rve = RVE(; distribution_shape = Ellipsoid(1.0))
    add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 3.0), Dict(:C => iso(10.0, -0.4)); fraction = :rest)
    add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 3.0), Dict(:C => iso(30.0, -0.3)); fraction = 0.4)
    estimates = map((AndersonDefault(), NewtonDefault())) do algorithm
        C = homogenize(rve, SelfConsistent(; algorithm, abstol = 1.0e-12, reltol = 1.0e-12, maxiters = 300))
        @test C isa TensND.TensTI{4, Float64, 5}
        @test TensND.coefficients(C)[3] < 0
        @test S._sc_step(rve, C, :C) ≈ C rtol = 1.0e-11
        C
    end
    @test (estimates[1]) ≈ (estimates[2]) rtol = 1.0e-11
end

@testset "NewtonDefault — singular Jacobian, failed line search, failing step" begin
    S = MeanFieldHomogenization.Schemes
    debug = Base.CoreLogging.Debug

    # A map that leaves β where it is: the Jacobian has a zero column, the LU
    # factorization fails, and the Tikhonov-regularized step solves for α alone.
    step_singular(x) = ((α, β) = TensND.coefficients(x); TensISO{3}(α + (7.0 - α) / 2, β))
    x = @test_logs (:debug, r"singular Jacobian") min_level = debug match_mode = :any S._solve_sc(
        NewtonDefault(), step_singular, TensISO{3}(1.0, 2.0)
    )
    @test TensND.coefficients(x)[1] ≈ 7.0 rtol = 1.0e-9
    @test TensND.coefficients(x)[2] == 2.0

    # No fixed point in α, and a residual 1 + 1e-12 sin(1e12 α), under 1 % of the
    # iterate so that Newton starts at once, that no step of the line search reduces
    # by the Armijo fraction: every iteration falls back on a Picard step, so two
    # iterations return step(step(x₀)).
    step_flat(x) = ((α, β) = TensND.coefficients(x); TensISO{3}(α + 1 + 1.0e-12 * sin(1.0e12 * α), β + (200.0 - β) / 2))
    x₀ = TensISO{3}(500.0, 200.0)
    x = @test_logs (:info, r"line search failed") match_mode = :any S._solve_sc(
        NewtonDefault(), step_flat, x₀; maxiters = 2, verbose = true
    )
    @test collect(TensND.coefficients(x)) ≈ collect(TensND.coefficients(step_flat(step_flat(x₀)))) rtol = 1.0e-14
    # A residual of the size of the iterate: the Picard steps that choose the basin
    # take the whole budget, so that two iterations are still two Picard steps.
    step_far(x) = ((α, β) = TensND.coefficients(x); TensISO{3}(α + 1, β))
    x = S._solve_sc(NewtonDefault(), step_far, TensISO{3}(5.0, 2.0); maxiters = 2)
    @test collect(TensND.coefficients(x)) ≈ [7.0, 2.0] rtol = 1.0e-14

    # A step that fails at the seed fails in the main loop too, with its own error.
    @test_throws ErrorException("boom") S._solve_sc(NewtonDefault(), x -> error("boom"), x₀)
end

@testset "NewtonDefault beyond percolation — the physical root" begin
    # At 60 % of spheres 1000 times as stiff, Newton from the matrix property heads
    # for a root of negative stiffness, which the positivity guard flattened into a
    # zero Jacobian (a `SingularException`): the Picard steps that start the solver
    # choose the physical basin. Conduction: Bruggeman's closed form, the positive
    # root of Σ f (kᵢ − k)/(kᵢ + 2k) = 0. Elasticity, with and without an isotropic
    # family of cracks: the converged Picard iteration.
    k₁, k₂, f = 1.0, 1000.0, 0.6
    b = (3f - 1) * k₂ + (2 - 3f) * k₁
    rK = RVE()
    add_phase!(rK, :M, Ellipsoid(1.0), Dict(:K => TensISO{3}(k₁)); fraction = :rest)
    add_phase!(rK, :I, Ellipsoid(1.0), Dict(:K => TensISO{3}(k₂)); fraction = f)
    K = homogenize(rK, SelfConsistent(algorithm = NewtonDefault(), reltol = 1.0e-13), :K)
    @test TensND.coefficients(K)[1] ≈ (b + sqrt(b^2 + 8k₁ * k₂)) / 4 rtol = 1.0e-12
    Cm, Ci = TensISO{3}(30.0, 12.0), TensISO{3}(3.0e4, 1.4e4)
    for ε in (0.0, 0.3)
        r = RVE()
        add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => Cm); fraction = :rest)
        add_phase!(r, :I, Ellipsoid(1.0), Dict(:C => Ci); fraction = f)
        ε > 0 && add_phase!(r, :F, PennyCrack(1.0), Dict(:C => Cm); density = ε, symmetrize = :iso)
        picard = homogenize(r, SelfConsistent(reltol = 1.0e-14, abstol = 0.0, maxiters = 2000), :C)
        newton = homogenize(r, SelfConsistent(algorithm = NewtonDefault(), reltol = 1.0e-13), :C)
        @test collect(TensND.coefficients(newton)) ≈ collect(TensND.coefficients(picard)) rtol = 1.0e-11
    end
end

@testset "major-symmetric part of a transversely isotropic 2nd-order tensor" begin
    n = normalize([0.3, -0.5, 0.8])
    P = TensND.TensTI{2}(2.0, 5.0, 0.7, n)            # carries a skew part c·w
    S = MeanFieldHomogenization.Schemes._major_symmetrize(P)
    A = Matrix(TensND.canonical_components(P))
    @test Matrix(TensND.canonical_components(S)) ≈ (A + transpose(A)) / 2
    Q = TensND.TensTI{2}(2.0, 5.0, n)
    @test MeanFieldHomogenization.Schemes._major_symmetrize(Q) === Q
end
