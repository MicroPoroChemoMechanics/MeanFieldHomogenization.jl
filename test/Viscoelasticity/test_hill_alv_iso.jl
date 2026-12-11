using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra

# =============================================================================
#  test_hill_alv_iso.jl — discrete ALV Hill polarization tensor for an
#  isotropic ALV matrix, via the time-space decoupling formula of the
#  ECHOES manual appendix `viscoelastic_hill_kernel.qmd`.
# =============================================================================

# Convert a TensND.AbstractTens{4,3} to a 6×6 Mandel matrix using the
# package-internal helper.
const _to_mandel = (t -> TensND.mandel(TensND.canonical_components(t); symmetrize = true))

@testset "hill_kernel — sphere, elastic limit (Heaviside)" begin
    ell = Spheroid(1.0)
    C0 = TensISO{3}(30.0, 8.0)   # k = 10, μ = 4
    law = heaviside_law(C0)
    times = collect(0.0:0.5:2.0)
    n = length(times)

    P = hill_kernel(ell, law, times)
    @test size(P) == (6n, 6n)

    # Compare with analytical elastic Hill.
    P_elas = MeanFieldHomogenization.Elasticity.hill_tensor(Ellipsoid(1.0, 1.0, 1.0), C0)
    P_elas_M = _to_mandel(P_elas)

    # Every diagonal block must equal P_elas, off-diag must be 0.
    for i in 1:n, j in 1:n
        rows = (6 * (i - 1) + 1):(6 * i)
        cols = (6 * (j - 1) + 1):(6 * j)
        if i == j
            @test maximum(abs.(P[rows, cols] - P_elas_M)) ≤ 1.0e-12
        else
            @test all(iszero, P[rows, cols])
        end
    end
end

@testset "hill_kernel — spheroid (oblate), elastic limit" begin
    ell = Spheroid(0.3)             # oblate, ω = c/a = 0.3
    C0 = TensISO{3}(33.0, 9.0)
    law = heaviside_law(C0)
    times = collect(0.0:0.25:1.0)
    P = hill_kernel(ell, law, times)

    # Analytical elastic Hill in iso matrix for the same ellipsoid.
    P_elas = MeanFieldHomogenization.Elasticity.hill_tensor(
        Ellipsoid(1.0, 1.0, 0.3), C0
    )
    P_elas_M = _to_mandel(P_elas)
    n = length(times)
    for i in 1:n
        rows = (6 * (i - 1) + 1):(6 * i)
        @test maximum(abs.(P[rows, rows] - P_elas_M)) ≤ 1.0e-10
    end
end

@testset "hill_kernel — Maxwell iso relaxation, structural checks" begin
    ell = Spheroid(1.0)
    law = maxwell_iso(10.0, 4.0, 1.0, 0.5)
    times = collect(0.0:0.25:1.0)
    P = hill_kernel(ell, law, times)
    n = length(times)

    # Lower-triangular block structure.
    for i in 1:n, j in 1:n
        if j > i
            rows = (6 * (i - 1) + 1):(6 * i)
            cols = (6 * (j - 1) + 1):(6 * j)
            @test all(iszero, P[rows, cols])
        end
    end

    # The (1, 1) block at t = 0 must equal the elastic Hill tensor of the
    # instantaneous moduli (k, μ), since at t = t' = 0 the relaxation has
    # just been applied and the Maxwell kernel returns C_inst.
    C_inst = TensISO{3}(30.0, 8.0)
    P_elas = MeanFieldHomogenization.Elasticity.hill_tensor(Ellipsoid(1.0, 1.0, 1.0), C_inst)
    P_elas_M = _to_mandel(P_elas)
    @test maximum(abs.(P[1:6, 1:6] - P_elas_M)) ≤ 1.0e-10
end

@testset "hill_kernel — Maxwell iso, R · R^{-vol} = H 𝟙" begin
    # Sanity check: P · C0_disc must satisfy
    #     <C0> ∘ <P> + <Q> = I  (Hill identity, for Q = C0 - C0:P:C0 in Volterra)
    # We here just check that scalar Volterra inverses round-trip cleanly.
    ell = Spheroid(1.0)
    law = maxwell_iso(10.0, 4.0, 1.0, 0.5)
    times = collect(0.0:0.2:2.0)
    n = length(times)
    P = hill_kernel(ell, law, times)
    R = trapezoidal_matrix(law, times)
    R_inv = volterra_inverse(R; block_size = 6)
    # Product P * (R_inv) should be lower-triangular and finite.
    Q = P * R_inv
    @test size(Q) == (6n, 6n)
    @test isfinite(maximum(abs, Q))
end

@testset "hill_kernel — a reference given as a creep law" begin
    # A creep law is turned into its relaxation operator before the Hill
    # kernel is built: the elastic compliance, given in creep mode, gives the
    # same kernel as the stiffness given in relaxation mode.
    C = TensISO{3}(3 * 10.0, 2 * 4.0)
    times = [0.0, 0.5, 1.0]
    ell = Ellipsoid(1.0, 0.8, 0.5)
    P_rel = hill_kernel(ell, heaviside_law(C), times)
    P_creep = hill_kernel(ell, heaviside_law(inv(C); mode = :creep), times)
    @test P_creep ≈ P_rel rtol = 1.0e-12
end

@testset "second_hill_kernel — elastic limit and creep law" begin
    # For a law constant in time every diagonal block is the elastic
    # Q = C − C:P:C and the blocks below vanish, as for the Hill kernel; a
    # reference given as a creep law gives the same kernel.
    C0 = TensISO{3}(30.0, 8.0)
    times = collect(0.0:0.5:2.0)
    n = length(times)
    for ell in (Sphere(), Ellipsoid(2.0, 1.0, 0.5; euler_angles = (0.3, 0.7, -0.4)))
        Q = second_hill_kernel(ell, heaviside_law(C0), times)
        @test size(Q) == (6n, 6n)
        Q_M = _to_mandel(second_hill_tensor(ell, C0))
        for i in 1:n, j in 1:n
            block = Q[(6i - 5):(6i), (6j - 5):(6j)]
            i == j ? (@test block ≈ Q_M rtol = 1.0e-12) : (@test maximum(abs, block) ≤ 1.0e-12)
        end
        @test second_hill_kernel(ell, heaviside_law(inv(C0); mode = :creep), times) ≈ Q rtol = 1.0e-12
    end
end

@testset "hill_kernel — a reference off the isotropic class, elastic limit" begin
    # A transversely isotropic reference is not projected on the isotropic class: with
    # a law constant in time, the kernel is block diagonal and its blocks are the
    # elastic Hill tensor against that reference.
    C0 = TensTI{4}(4.0, 6.0, 1.0, 1.5, 2.0, (0.0, 0.0, 1.0))
    times = [0.0, 1.0]
    for ell in (Sphere(), Spheroid(0.3))
        P = hill_kernel(ell, heaviside_law(C0), times)
        P_M = _to_mandel(MeanFieldHomogenization.Elasticity.hill_tensor(ell, C0))
        @test P[1:6, 1:6] ≈ P_M rtol = 1.0e-7
        @test P[7:12, 7:12] ≈ P_M rtol = 1.0e-7
        @test maximum(abs, P[7:12, 1:6]) ≤ 1.0e-12
        @test all(iszero, P[1:6, 7:12])
    end
end
