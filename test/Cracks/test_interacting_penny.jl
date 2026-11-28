# Interacting circular cracks of an isotropic solid, by the method of average
# tractions (Kachanov and Laures 1989). The fields of a uniformly loaded crack
# are checked against the equations they solve (equilibrium, Beltrami–Michell
# compatibility, the tractions on the faces); one crack against the closed-form
# factors of an isolated crack; a configuration rotated at random against the
# same one unrotated; and pairs of cracks against the values printed in the
# article, which the method reproduces to their last digit.

using Test
using MeanFieldHomogenization
using TensND
using StaticArrays
using LinearAlgebra
using ForwardDiff
using Random

const CR_IP = MeanFieldHomogenization.Cracks
_iso_IP(ν) = TensISO{3}(1 / (1 - 2ν), 1 / (1 + ν))                     # E = 1
_tens_IP(f) = TensND.Tens(TensND.Tensors.SymmetricTensor{2, 3}(f))
const Σn_IP = _tens_IP((i, j) -> i == j == 3 ? 1.0 : 0.0)
const Σs_IP = _tens_IP((i, j) -> (i, j) in ((1, 3), (3, 1)) ? 1.0 : 0.0)

@testset "the fields of a loaded crack solve the problem" begin
    a, ν = 1.0, 0.25
    F(x, p, τ) = CR_IP._penny_field(x[1], x[2], x[3], a, ν, p, τ)
    loads = ((1.0, 0.0im), (0.0, 1.0 + 0.0im), (0.0, 0.7 - 0.4im))
    points = [SVector(0.3, 0.7, 0.4), SVector(1.6, -0.4, 0.2), SVector(-0.2, 0.1, 1.5), SVector(0.5, -1.1, -0.3), SVector(0.2, 0.3, -0.8)]
    for (p, τ) in loads, x in points
        J = ForwardDiff.jacobian(y -> vec(F(y, p, τ)), x)
        @test maximum(abs, [sum(J[3(j - 1) + i, j] for j in 1:3) for i in 1:3]) < 1.0e-12
        trH = ForwardDiff.hessian(y -> tr(F(y, p, τ)), x)
        @test maximum(abs(tr(ForwardDiff.hessian(y -> F(y, p, τ)[i, j], x)) + trH[i, j] / (1 + ν)) for i in 1:3, j in 1:3) < 1.0e-12
    end
    # The faces carry the opposite of the load; the plane off the crack carries
    # no shear under a normal load, no normal stress under a shear load.
    for (p, τ) in loads, z in (0.0, -0.0)
        σ = F(SVector(0.4, 0.3, z), p, τ)
        @test σ[3, 3] ≈ -p atol = 1.0e-14
        @test complex(σ[1, 3], σ[2, 3]) ≈ -τ atol = 1.0e-14
    end
    # On the axis, where the phase of a point is undefined, the field is the
    # limit of its neighbors.
    for (p, τ) in loads
        @test F(SVector(0.0, 0.0, 0.7), p, τ) ≈ F(SVector(1.0e-9, 0.0, 0.7), p, τ) rtol = 1.0e-7
    end
    @test F(SVector(1.4, 0.3, 0.0), 1.0, 0.0im)[1, 3] == 0
    @test F(SVector(1.4, 0.3, 0.0), 0.0, 1.0 + 0im)[3, 3] == 0
end

@testset "one crack: the isolated factors" begin
    for ν in (0.0, 0.25, 0.45)
        r = only(sif([[0.0, 0, 0] => PennyCrack(2.0)], _iso_IP(ν), Σn_IP + 0.6 * Σs_IP; angles = [0.0, 0.7, 2.5]))
        @test r.K_I ≈ fill(2 * sqrt(2.0 / π), 3) rtol = 1.0e-9
        @test r.K_II ≈ 0.6 * 4 * sqrt(2.0 / π) / (2 - ν) .* cos.(r.angles) rtol = 1.0e-9
        @test r.K_III ≈ -0.6 * 4 * (1 - ν) * sqrt(2.0 / π) / (2 - ν) .* sin.(r.angles) rtol = 1.0e-9 atol = 1.0e-12
        @test r.traction ≈ SVector(1.0, 0.6, 0.0)
    end
end

@testset "a rotated configuration gives the same factors" begin
    Q = SMatrix{3, 3}(Matrix(qr(randn(MersenneTwister(11), 3, 3)).Q))
    det(Q) < 0 && (Q = Q * SDiagonal(1, 1, -1))
    θ, φ = acos(Q[3, 3]), atan(Q[2, 3], Q[1, 3])
    base = PennyCrack(1.0)
    # The rotated crack has the normal Q e₃; its in-plane axes differ from Q e₁,
    # Q e₂ by a rotation about the normal, which shifts the angles of its front.
    rotated = PennyCrack(1.0; euler_angles = (θ, φ))
    R = reduce(hcat, (TensND.canonical_components(TensND.tens_basis(CR_IP.crack_basis(rotated), i)) for i in 1:3))
    ψ = atan(dot(R[:, 2], Q[:, 1]), dot(R[:, 1], Q[:, 1]))
    Σ = Σn_IP + 0.5 * Σs_IP + 0.3 * _tens_IP((i, j) -> (i, j) in ((1, 2), (2, 1)) ? 1.0 : 0.0)
    ΣQ = _tens_IP((i, j) -> (Q * SMatrix{3, 3}(TensND.canonical_components(Σ)) * transpose(Q))[i, j])
    angles = [0.3, 1.9, 4.0]
    ref = sif([[0.0, 0, 0] => base, [0.4, 0.0, 0.9] => base], _iso_IP(0.3), Σ; angles)
    rot = sif([[0.0, 0, 0] => rotated, Q * [0.4, 0.0, 0.9] => rotated], _iso_IP(0.3), ΣQ; angles = angles .+ ψ)
    for (r, s) in zip(rot, ref)
        @test r.K_I ≈ s.K_I rtol = 1.0e-7
        @test r.K_II ≈ s.K_II rtol = 1.0e-7
        @test r.K_III ≈ s.K_III rtol = 1.0e-7
    end
end

@testset "two cracks: the values of Kachanov and Laures" begin
    # Their factors are written without √(2π): K/K⁰ ratios compare directly, and
    # the factors of their Table 3 are K/(√(2π) τ √a) here.
    two(d, offset) = [[0.0, 0, 0] => PennyCrack(1.0), offset(d) => PennyCrack(1.0)]
    coplanar(d) = [2 + 2d, 0.0, 0.0]
    stacked(d) = [0.0, 0.0, 2d]
    KI₀ = 2 / sqrt(π)
    KII₀(ν) = 4 / sqrt(π) / (2 - ν)
    # Table 2 (coplanar, normal load): max K_I/K_I⁰ and ⟨p⟩/p∞.
    for (d, K, p) in ((0.05, 1.2964, 1.0529), (0.25, 1.0639, 1.0214), (1.0, 1.0067, 1.0038))
        r = first(sif(two(d, coplanar), _iso_IP(0.25), Σn_IP; angles = [0.0]))
        @test r.K_I[1] / KI₀ ≈ K atol = 1.0e-4
        @test r.traction[1] ≈ p atol = 1.0e-4
    end
    # Table 5 (stacked, normal load).
    for (d, K, p) in ((0.5, 0.8249, 0.7777), (1.0, 0.9176, 0.9073))
        r = first(sif(two(d, stacked), _iso_IP(0.25), Σn_IP; angles = [0.0]))
        @test r.K_I[1] / KI₀ ≈ K atol = 1.0e-4
        @test r.traction[1] ≈ p atol = 1.0e-4
    end
    # Table 6 (stacked, shear load): K_II/K_II⁰.
    r = first(sif(two(0.5, stacked), _iso_IP(0.25), Σs_IP; angles = [0.0]))
    @test r.K_II[1] / KII₀(0.25) ≈ 0.9487 atol = 1.0e-4
    # Table 4 (coplanar, shear along the line of the centers), which holds for ν = 0.25.
    for (d, K, t) in ((0.005, 2.0246, 1.1017), (0.25, 1.0833, 1.0292))
        r = first(sif(two(d, coplanar), _iso_IP(0.25), Σs_IP; angles = [0.0]))
        @test r.K_II[1] / KII₀(0.25) ≈ K atol = 2.0e-4
        @test r.traction[2] ≈ t atol = 1.0e-4
    end
    # Table 3 (coplanar, shear, ν = 0.5, Δ/2a = 0.005), around the front.
    ν = 0.5 - 1.0e-12
    r = first(sif(two(0.005, coplanar), _iso_IP(ν), Σs_IP; angles = [0.0, π / 4, π / 2, π]))
    @test r.K_II ./ sqrt(2π) ≈ [1.3136, 0.4605, -0.0159, -0.6259] atol = 2.0e-4
    @test r.K_III[2] / sqrt(2π) ≈ -0.258 atol = 1.0e-4
end

@testset "derivatives and refusals" begin
    # The derivative of the mean traction along the spacing of two stacked
    # cracks: automatic differentiation against a central difference, used as
    # the reference of this test only, no closed form being known.
    mean(d) = first(sif([[0.0, 0, 0] => PennyCrack(1.0), [0.0, 0.0, d] => PennyCrack(1.0)], _iso_IP(0.25), Σn_IP; angles = [0.0])).traction[1]
    h = 1.0e-4
    @test ForwardDiff.derivative(mean, 1.0) ≈ (mean(1.0 + h) - mean(1.0 - h)) / 2h rtol = 1.0e-6
    # The factor of one crack along its radius: K ∝ √a.
    K(a) = only(sif([[0.0, 0, 0] => PennyCrack(a)], _iso_IP(0.25), Σn_IP; angles = [0.0])).K_I[1]
    @test ForwardDiff.derivative(K, 2.0) ≈ K(2.0) / 4 rtol = 1.0e-9
    @test_throws ArgumentError sif([[0.0, 0, 0] => EllipticCrack(1.0, 0.5)], _iso_IP(0.25), Σn_IP)
end
