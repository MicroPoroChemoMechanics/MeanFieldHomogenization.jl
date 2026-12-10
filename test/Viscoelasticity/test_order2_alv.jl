using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff

# =============================================================================
#  test_order2_alv.jl — order-2 (vector-tensor) ALV homogenization:
#  Heaviside elastic limit must match `homogenize` on the conductivity API.
# =============================================================================

@testset "order2_alv — iso matrix + sphere inclusion (elastic limit)" begin
    α_M = 2.0; α_I = 5.0
    times = collect(range(0.0, 1.0; length = 4))
    K_M_t = TensISO{3}(α_M)
    K_I_t = TensISO{3}(α_I)
    law_M = heaviside_law(K_M_t)
    law_I = heaviside_law(K_I_t)

    # Elastic reference
    rve_el = RVE()
    add_phase!(rve_el, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K_M_t); fraction = :rest)
    add_phase!(rve_el, :I, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K_I_t); fraction = 0.2)
    K_el = TensND.components(homogenize(rve_el, MoriTanaka(), :K))

    # ALV
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => law_M); fraction = :rest)
    add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => law_I); fraction = 0.2)
    K_alv = homogenize_alv_order2(rve, MoriTanaka(), :K; times = times)

    n = length(times)
    @test size(K_alv) == (3 * n, 3 * n)
    for i in 1:n
        rows = (3 * (i - 1) + 1):(3 * i)
        @test isapprox(K_alv[rows, rows], K_el; atol = 1.0e-12)
        for j in 1:(i - 1)
            cols = (3 * (j - 1) + 1):(3 * j)
            @test maximum(abs, K_alv[rows, cols]) ≤ 1.0e-12
        end
    end
end

@testset "order2_alv — iso matrix + spheroid (TI elastic limit)" begin
    α_M = 2.0; α_I = 5.0
    times = collect(range(0.0, 1.0; length = 3))
    K_M_t = TensISO{3}(α_M)
    K_I_t = TensISO{3}(α_I)
    law_M = heaviside_law(K_M_t)
    law_I = heaviside_law(K_I_t)
    omega = 0.5

    rve_el = RVE()
    add_phase!(rve_el, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K_M_t); fraction = :rest)
    add_phase!(rve_el, :I, Spheroid(omega), Dict(:K => K_I_t); fraction = 0.3)
    K_el = TensND.components(homogenize(rve_el, MoriTanaka(), :K))

    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => law_M); fraction = :rest)
    add_phase!(rve, :I, Spheroid(omega), Dict(:K => law_I); fraction = 0.3)
    K_alv = homogenize_alv_order2(rve, MoriTanaka(), :K; times = times)
    @test isapprox(K_alv[1:3, 1:3], K_el; atol = 1.0e-12)
end

@testset "order2_alv — Voigt / Reuss / Dilute / Maxwell elastic limit" begin
    α_M = 2.0; α_I = 5.0
    times = collect(range(0.0, 1.0; length = 4))
    K_M_t = TensISO{3}(α_M)
    K_I_t = TensISO{3}(α_I)
    law_M = heaviside_law(K_M_t)
    law_I = heaviside_law(K_I_t)
    f_I = 0.25

    function _setup_alv()
        rve = RVE(; distribution_shape = Sphere())
        add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => law_M); fraction = :rest)
        add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => law_I); fraction = f_I)
        return rve
    end
    function _setup_el()
        rve = RVE(; distribution_shape = Sphere())
        add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K_M_t); fraction = :rest)
        add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K_I_t); fraction = f_I)
        return rve
    end

    for sch in (Voigt(), Reuss(), Dilute(), MoriTanaka(), Maxwell())
        K_el = TensND.components(homogenize(_setup_el(), sch, :K))
        K_alv = homogenize_alv_order2(_setup_alv(), sch, :K; times = times)
        @test isapprox(K_alv[1:3, 1:3], K_el; atol = 1.0e-12)
    end
end

@testset "order2_alv — iso parameter round-trip" begin
    n = 4
    α = randn(n, n)
    M = iso_order2_blocks_from_params(α)
    @test size(M) == (3n, 3n)
    @test MeanFieldHomogenization.Viscoelasticity._is_iso_order2_block(M)
    α_back = iso_order2_params_from_blocks(M)
    @test isapprox(α, α_back; atol = 1.0e-14)
end

@testset "order-2 ALV — Mori-Tanaka is Maxwell for one family of spheres" begin
    # (f₀ 1 + f A)^{-∘} = (1 − f P ΔK A)^{-∘} holds for Volterra operators, which
    # do not commute: with an aging inclusion on a non-uniform grid, Mori-Tanaka
    # must put that inverse on the right of Σ f N, as Maxwell does.
    times = [0.0, 0.3, 0.7, 1.2, 2.0]
    K0 = ViscoLaw((t, tp) -> t >= tp ? TensISO{3}(2.0 * exp(-(t - tp) / 0.9)) : TensISO{3}(0.0))
    K1 = ViscoLaw((t, tp) -> t >= tp ? TensISO{3}(5.0 * (1 + 0.5tp) * exp(-(t - tp) / 1.4)) : TensISO{3}(0.0))
    rve = RVE(; distribution_shape = Ellipsoid(1.0, 1.0, 1.0))
    add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K0); fraction = :rest)
    add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K1); fraction = 0.3)
    @test homogenize_alv(rve, MoriTanaka(), :K; times) ≈ homogenize_alv(rve, Maxwell(), :K; times) rtol = 1.0e-12
    # A scheme without an order-2 implementation says so.
    @test_throws "has no order-2" homogenize_alv(rve, EquivalentInclusion(), :K; times)
end

@testset "order-2 ALV — asymmetric self-consistent: Echoes, elastic limit, Newton" begin
    # Echoes `homogenize_visco(…, scheme = ASC, unitsize = 3)` on an aging Maxwell
    # matrix and aging Kelvin spheres (scripts/bench_echoes/alv_harness, case g4, on
    # three instants): the conductivity kernel of the result.
    g(tp) = 1 - 0.5 * exp(-tp)
    times = [0.1, 0.5, 2.0]
    K_M = ViscoLaw((t, tp) -> TensISO{3}(g(tp) * (0.5 + 5.0 * exp(-(t - tp) / 2.0))))
    K_I = ViscoLaw((t, tp) -> TensISO{3}(1 / 10.0 + (1 - exp(-(t - tp) / 1.5)) / (4.0 * g(tp))), :creep)
    rve = RVE()
    add_phase!(rve, :M, Sphere(), Dict(:K => K_M); fraction = :rest)
    add_phase!(rve, :I, Sphere(), Dict(:K => K_I); fraction = 0.4)
    k = iso_order2_params_from_blocks(homogenize_alv(rve, AsymmetricSelfConsistent(:M; reltol = 1.0e-14), :K; times))
    ref = [5.136399124402743 0.0 0.0; -1.4761384881311708 4.31697804559142 0.0; -0.18075626805017733 -2.9436794441176257 3.985995740647445]
    @test k ≈ ref rtol = 1.0e-9
    @test Matrix(homogenize_alv(rve, AsymmetricSelfConsistent(:M; algorithm = NewtonDefault(), reltol = 1.0e-12), :K; times)) ≈
        Matrix(homogenize_alv(rve, AsymmetricSelfConsistent(:M; reltol = 1.0e-14), :K; times)) rtol = 1.0e-10
    # Under constant kernels, the elastic asymmetric estimate at every instant, with
    # insulating cracks (the compliance form) and softer or stiffer spheres.
    for (k_I, f) in ((10.0, 0.3), (0.1, 0.4))
        el, al = RVE(), RVE()
        for (r, w) in ((el, identity), (al, heaviside_law))
            add_phase!(r, :M, Sphere(), Dict(:K => w(TensISO{3}(2.0))); fraction = :rest)
            add_phase!(r, :I, Sphere(), Dict(:K => w(TensISO{3}(k_I))); fraction = f)
            add_phase!(r, :F, PennyCrack(1.0), Dict(:K => w(TensISO{3}(2.0))); density = 0.1, symmetrize = :iso)
        end
        E = Array(canonical_components(homogenize(el, AsymmetricSelfConsistent(:M; reltol = 1.0e-14), :K)))
        A = Matrix(homogenize_alv(al, AsymmetricSelfConsistent(:M; reltol = 1.0e-14, maxiters = 3000), :K; times))
        @test A[4:6, 4:6] ≈ E rtol = 1.0e-9
    end
    # Aligned spheroids: an estimate transversely isotropic about e₃, the elastic one
    # under constant kernels.
    el, al = RVE(), RVE()
    for (r, w) in ((el, identity), (al, heaviside_law))
        add_phase!(r, :M, Sphere(), Dict(:K => w(TensISO{3}(2.0))); fraction = :rest)
        add_phase!(r, :I, Spheroid(0.3), Dict(:K => w(TensISO{3}(10.0))); fraction = 0.2)
    end
    R = homogenize_alv(al, AsymmetricSelfConsistent(:M; reltol = 1.0e-14), :K; times)
    @test R.class isa TensTI{2}
    E = Array(canonical_components(homogenize(el, AsymmetricSelfConsistent(:M; reltol = 1.0e-14), :K)))
    @test all(i -> isapprox(Matrix(R)[(3i - 2):(3i), (3i - 2):(3i)], E; rtol = 1.0e-9), eachindex(times))
end

@testset "order-2 ALV — self-consistent, Echoes reference" begin
    # Spheres of an aging conductivity in a relaxing matrix; the running
    # estimate is the reference of the order-2 Hill kernel. Reference: Echoes
    # `homogenize_visco(…, scheme = SC, unitsize = 3)`.
    times = [0.0, 0.4, 1.5]
    K0 = ViscoLaw((t, tp) -> t >= tp ? TensISO{3}(2.0 * exp(-(t - tp) / 0.9)) : TensISO{3}(0.0))
    K1 = ViscoLaw((t, tp) -> t >= tp ? TensISO{3}(5.0 * (1 + 0.5tp) * exp(-(t - tp) / 1.4)) : TensISO{3}(0.0))
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K0); fraction = :rest)
    add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K1); fraction = 0.3)
    k = iso_order2_params_from_blocks(homogenize_alv(rve, SelfConsistent(), :K; times))
    ref = [2.7010986358240276 0.0 0.0; -0.525261005076115 2.3571353808689532 0.0; -0.18236479432613548 -1.3361447591686293 2.1520634386635447]
    @test k ≈ ref rtol = 1.0e-8
    # Stopped before convergence, the iteration returns its last iterate.
    early = homogenize_alv(rve, SelfConsistent(; maxiters = 1), :K; times)
    @test size(early) == (9, 9) && !(iso_order2_params_from_blocks(early) ≈ ref)
    # An aligned spheroid makes the running estimate transversely isotropic about
    # e₃; the Newton solver, on the blocks of an isotropic estimate, refuses it.
    r = RVE()
    add_phase!(r, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K0); fraction = :rest)
    add_phase!(r, :I, Spheroid(0.3), Dict(:K => K1); fraction = 0.3)
    @test homogenize_alv(r, SelfConsistent(), :K; times).class isa TensTI{2}
    @test_throws "use the Picard iteration" homogenize_alv(r, SelfConsistent(algorithm = NewtonDefault()), :K; times)
end

@testset "order-2 ALV — Maxwell and PCW on the declared distribution" begin
    times = [0.0, 0.4, 1.5]
    K0 = ViscoLaw((t, tp) -> t >= tp ? TensISO{3}(2.0 * exp(-(t - tp) / 0.9)) : TensISO{3}(0.0))
    K1 = ViscoLaw((t, tp) -> t >= tp ? TensISO{3}(5.0 * (1 + 0.5tp) * exp(-(t - tp) / 1.4)) : TensISO{3}(0.0))
    function cell(distribution)
        r = RVE(; distribution_shape = distribution)
        add_phase!(r, :M, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K0); fraction = :rest)
        add_phase!(r, :I, Ellipsoid(1.0, 1.0, 1.0), Dict(:K => K1); fraction = 0.3)
        return r
    end
    oblate = cell(Spheroid(0.5))
    # The shape the RVE declares, not a sphere: it used to be a sphere whatever
    # the RVE said.
    @test !(homogenize_alv(oblate, Maxwell(), :K; times) ≈ homogenize_alv(cell(Ellipsoid(1.0, 1.0, 1.0)), Maxwell(), :K; times))
    @test homogenize_alv(oblate, PonteCastanedaWillis(), :K; times) ≈ homogenize_alv(oblate, Maxwell(), :K; times) rtol = 1.0e-12
    @test_throws ArgumentError homogenize_alv(cell(nothing), Maxwell(), :K; times)
end

@testset "second_hill_kernel_order2 — elastic limit" begin
    # Each diagonal block is the elastic K − K·P·K, (2k/3) 𝟏 for a sphere.
    k = 2.0
    times = collect(range(0.0, 1.0; length = 4))
    n = length(times)
    for ell in (Sphere(), Ellipsoid(3.0, 1.0, 0.4; euler_angles = (0.2, 0.9, 0.1)))
        Q = second_hill_kernel_order2(ell, heaviside_law(TensISO{3}(k)), times)
        @test size(Q) == (3n, 3n)
        Q_e = Array(canonical_components(second_hill_tensor(ell, TensISO{3}(k))))
        for i in 1:n, j in 1:n
            block = Q[(3i - 2):(3i), (3j - 2):(3j)]
            i == j ? (@test block ≈ Q_e rtol = 1.0e-12) : (@test maximum(abs, block) ≤ 1.0e-12)
        end
    end
    @test second_hill_kernel_order2(Sphere(), heaviside_law(TensISO{3}(k)), times)[1:3, 1:3] ≈ (2k / 3) * I(3) rtol = 1.0e-12
end

@testset "order2_alv — self-consistent in the classes, under ForwardDiff" begin
    # Scaling every conductivity by k scales the self-consistent estimate by k:
    # its derivative in k is the estimate at k = 1, whatever k.
    times = collect(range(0.0, 2.0; length = 5))
    function sc(k)
        r = RVE()
        add_phase!(r, :M, Sphere(), Dict(:K => ViscoLaw((t, tp) -> TensISO{3}(k * (2 + exp(-(t - tp)))))); fraction = :rest)
        add_phase!(r, :I, Ellipsoid(1.0, 1.0, 3.0), Dict(:K => heaviside_law(TensISO{3}(9k))); fraction = 0.3, symmetrize = :iso)
        return homogenize_alv(r, SelfConsistent(reltol = 1.0e-14), :K; times)
    end
    @test sc(1.0).class isa TensISO
    @test ForwardDiff.derivative(k -> Matrix(sc(k)), 1.7) ≈ Matrix(sc(1.0)) rtol = 1.0e-9
end

@testset "order2_alv — differential: stiffness ≡ compliance formulation, aging matrix" begin
    # The two formulations integrate the conductivity and the resistivity of the same
    # path: they agree to the tolerance of the integrator, the second through the
    # resistivity counterpart −R̃ ∘ Ñ ∘ R̃ of each contribution.
    times = collect(range(0.0, 2.0; length = 5))
    r = RVE()
    add_phase!(r, :M, Sphere(), Dict(:K => ViscoLaw((t, tp) -> (1 - 0.5exp(-tp)) * TensISO{3}(2 + exp(-(t - tp))))); fraction = :rest)
    add_phase!(r, :I, Ellipsoid(1.0, 1.0, 3.0), Dict(:K => heaviside_law(TensISO{3}(9.0))); fraction = 0.3, symmetrize = :iso)
    tol = (abstol = 1.0e-12, reltol = 1.0e-10)
    K_s = homogenize_alv(r, DifferentialScheme(; tol...), :K; times)
    K_c = homogenize_alv(r, DifferentialScheme(; formulation = :compliance, tol...), :K; times)
    @test isapprox(K_s, K_c; rtol = 1.0e-8)
end
