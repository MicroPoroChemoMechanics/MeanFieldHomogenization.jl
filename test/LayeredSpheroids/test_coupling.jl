using Test
using LinearAlgebra
import ForwardDiff
using MeanFieldHomogenization.LayeredSpheroids: coupling_matrices, _gamma_table

# =============================================================================
#  test_coupling.jl — interface coupling matrices I, J, K, L.
#
#  The default `:quadrature` path (stable in Float64) is cross-checked
#  against the `:series` path (faithful BigFloat monomial-coefficient
#  port of `spheroid_nlayers.py`, an independent derivation) — the two
#  should agree to machine precision for moderate 𝒩, exactly the point
#  of the precision argument in the paper's numerical-convergence
#  appendix (`eq:maxlogcij`).
# =============================================================================

@testset "coupling_matrices — γ table against known Legendre products" begin
    # Coefficients of Pᵢ(x)·Pⱼ(x), i,j = 0,…,5 (rational, hand-derived).
    refs = Dict(
        (0, 0) => [1.0],
        (1, 1) => [0.0, 0.0, 1.0],
        (1, 2) => [0.0, -0.5, 0.0, 1.5],
        (2, 2) => [0.25, 0.0, -1.5, 0.0, 2.25],
        (3, 3) => [0.0, 0.0, 2.25, 0.0, -7.5, 0.0, 6.25],
    )
    γ = _gamma_table(6, BigFloat)
    for ((i, j), ref) in refs
        @test length(γ[i + 1, j + 1]) == length(ref)
        @test all(isapprox.(Float64.(γ[i + 1, j + 1]), ref; atol = 1.0e-12))
    end
end

@testset "coupling_matrices — an unknown method is refused" begin
    @test_throws ArgumentError coupling_matrices(1.3, 2; method = :spline)
end

@testset "coupling_matrices — quadrature ≡ series (prolate)" begin
    for q in (1.3, 1.7, 3.3, 10.0), Nseries in (1, 2, 3, 5)
        I, J, K, L = coupling_matrices(q, Nseries; method = :quadrature)
        Is, Js, Ks, Ls = coupling_matrices(q, Nseries; method = :series)
        @test norm(I - Is) / max(norm(Is), 1) < 1.0e-10
        @test norm(J - Js) / max(norm(Js), 1) < 1.0e-10
        @test norm(K - Ks) / max(norm(Ks), 1) < 1.0e-10
        @test norm(L - Ls) / max(norm(Ls), 1) < 1.0e-10
    end
end

@testset "coupling_matrices — quadrature ≡ series (oblate, q = iτ)" begin
    for τ in (1.5, 4.0), Nseries in (2, 4, 6)
        q = im * τ
        I, J, K, L = coupling_matrices(q, Nseries; method = :quadrature)
        Is, Js, Ks, Ls = coupling_matrices(q, Nseries; method = :series)
        @test norm(I - Is) / max(norm(Is), 1) < 1.0e-10
        @test norm(J - Js) / max(norm(Js), 1) < 1.0e-10
        @test norm(K - Ks) / max(norm(Ks), 1) < 1.0e-10
        @test norm(L - Ls) / max(norm(Ls), 1) < 1.0e-10
    end
end

@testset "coupling_matrices — symmetry" begin
    I, J, K, L = coupling_matrices(2.1, 5; method = :quadrature)
    @test I ≈ I'
    @test J ≈ J'
    @test K ≈ K'
    @test L ≈ L'
end

# =============================================================================
#  Precision. The quadrature has no alternating sum, so it keeps the precision
#  of the data; the monomial series loses about 0.8 (2𝒩 − 1) digits and is
#  carried at the precision of the data plus that loss. Each route is checked
#  against the other at a higher precision, and against a closed form.
# =============================================================================

_relerr(a, b) = Float64(norm(a - b) / norm(b))

# degree 1, order 0: I₁₁ = ∫ x² / √(q² − x²) dx over [−1, 1]
_I11(q) = q^2 * asin(1 / q) - sqrt(q^2 - 1)
_dI11(q) = 2q * asin(1 / q) - 2q / sqrt(q^2 - 1)
_d2I11(q) = 2 * asin(1 / q) - 4 / sqrt(q^2 - 1) + 2q^2 / sqrt(q^2 - 1)^3

@testset "coupling_matrices — extended precision is reached" begin
    𝒩 = 6
    for q in (big"1.3", im * big"1.5")
        ref = setprecision(BigFloat, 512) do
            coupling_matrices(q, 𝒩; method = :series)
        end
        quad, series = setprecision(BigFloat, 256) do
            coupling_matrices(q, 𝒩), coupling_matrices(q, 𝒩; method = :series)
        end
        @test real(eltype(quad[1])) === BigFloat
        # 256 bits are 77 digits
        @test all(<(1.0e-60), _relerr.(quad, ref))
        @test all(<(1.0e-70), _relerr.(series, ref))
        # Float64 data: both routes at machine precision, whatever 𝒩 costs the series
        q64 = Complex{Float64}(q)
        q64 = iszero(imag(q64)) ? real(q64) : q64
        ref64 = setprecision(BigFloat, 512) do
            coupling_matrices(big(q64), 𝒩; method = :series)
        end
        quad64 = coupling_matrices(q64, 𝒩)
        series64 = coupling_matrices(q64, 𝒩; method = :series)
        @test eltype(quad64[1]) === typeof(q64)
        @test all(<(1.0e-13), _relerr.(quad64, ref64))
        @test all(<(1.0e-15), _relerr.(series64, ref64))
    end
    setprecision(BigFloat, 256) do
        q = big"1.3"
        @test abs(coupling_matrices(q, 2)[1][1, 1] / _I11(q) - 1) < 1.0e-60
    end
end

@testset "coupling_matrices — derivatives, nested, and over BigFloat" begin
    f(q) = coupling_matrices(q, 2)[1][1, 1]
    q = 1.3
    @test f(q) ≈ _I11(q) rtol = 1.0e-14
    @test ForwardDiff.derivative(f, q) ≈ _dI11(q) rtol = 1.0e-13
    @test ForwardDiff.derivative(x -> ForwardDiff.derivative(f, x), q) ≈ _d2I11(q) rtol = 1.0e-12
    setprecision(BigFloat, 256) do
        qb = big"1.3"
        d = ForwardDiff.derivative(f, qb)
        @test d isa BigFloat
        @test abs(d / _dI11(qb) - 1) < 1.0e-60
    end
end

@testset "coupling_matrices — the series accepts an integer parameter" begin
    for (A, B) in zip(coupling_matrices(2, 3; method = :series), coupling_matrices(2.0, 3; method = :series))
        @test A ≈ B rtol = 1.0e-15
    end
end
