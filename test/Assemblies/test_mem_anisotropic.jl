using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using JSON
import Symbolics
isdefined(@__MODULE__, :rotate4) || include(joinpath(@__DIR__, "..", "common.jl"))

# =============================================================================
#  Multipole expansion method — anisotropic constituents in conduction.
#
#  References: one particle in a domain of its own shape is Mori-Tanaka, which
#  MFH computes with the Hill tensors of anisotropic media; an isotropic
#  conductivity written as a plain tensor gives the isotropic route; the
#  anisotropy parameter of Kushch & Sevostianov (2014), Table 5.
# =============================================================================

const _MAN_LIT = joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "kushch2014.json")
_man_K(asm, s) = canonical_components(homogenize(asm, s, :K))
_man_rotation(θ) = [cos(θ) -sin(θ) 0; sin(θ) cos(θ) 0; 0 0 1] * [1 0 0; 0 cos(0.7) -sin(0.7); 0 sin(0.7) cos(0.7)]
# The derivatives added with the geometry all carry one tag: each closure
# handed to `ForwardDiff.derivative` compiles the whole expansion again for a
# tag of its own, which the memory of a test process does not hold for the
# closures of this file.
const _MAN_TAG = typeof(ForwardDiff.Tag(_man_K, Float64))
_man_derivative(f, x) = ForwardDiff.partials.(f(ForwardDiff.Dual{_MAN_TAG}(x, one(x))), 1)
function _man_one(K₀, shape, P, domain)
    asm = ParticleAssembly(; boundary = MixedBC(domain))
    add_matrix!(asm, Dict(:K => K₀))
    add_particle!(asm, :p, (0.0, 0.0, 0.0), shape, Dict(:K => P))
    return asm
end

@testset "MEM anisotropic — one particle is Mori-Tanaka" begin
    Q = _man_rotation(0.4)
    K₁ = Tens(Q * Diagonal([5.0, 2.0, 8.0]) * transpose(Q))
    cases = (
        # a rotated orthotropic sphere, spheroid and ellipsoid in an isotropic matrix
        (TensISO{3}(1.0), Sphere(), K₁, Sphere(2.0)),
        (TensISO{3}(1.0), Ellipsoid(1.0, 1.0, 0.5), K₁, Ellipsoid(2.0, 2.0, 1.0)),
        (TensISO{3}(1.0), Ellipsoid(1.5, 1.0, 0.5), K₁, Ellipsoid(3.0, 2.0, 1.0)),
        # an isotropic sphere in a transversely isotropic matrix: a spheroid once mapped
        (TensTI{2}(1.0, 4.0, (0.0, 0.0, 1.0)), Sphere(), TensISO{3}(10.0), Sphere(2.0)),
        # both anisotropic, the matrix orthotropic
        (Tens(Matrix(Diagonal([1.0, 2.0, 3.0]))), Ellipsoid(1.5, 1.0, 0.5), K₁, Ellipsoid(3.0, 2.0, 1.0)),
    )
    for (K₀, shape, P, domain) in cases, nmax in (1, 3)
        asm = _man_one(K₀, shape, P, domain)
        # to the accuracy of the quadrature of the Lamé functions for the ellipsoids
        @test _man_K(asm, MultipoleExpansion(; nmax)) ≈ _man_K(asm, MoriTanaka()) rtol = 1.0e-9
    end
end

@testset "MEM anisotropic — an isotropic tensor takes the isotropic route" begin
    pair(P, shape) = begin
        asm = ParticleAssembly(; boundary = MixedBC(8.0))
        add_matrix!(asm, Dict(:K => TensISO{3}(1.0)))
        add_particle!(asm, :a, (0.0, 0.0, 0.0), shape, Dict(:K => P))
        add_particle!(asm, :b, (0.3, 0.2, 2.3), shape, Dict(:K => P))
        asm
    end
    plain = Tens(Matrix(10.0I, 3, 3))
    for shape in (Sphere(), Ellipsoid(1.0, 1.0, 0.6))
        @test _man_K(pair(plain, shape), MultipoleExpansion(; nmax = 4)) ≈
            _man_K(pair(TensISO{3}(10.0), shape), MultipoleExpansion(; nmax = 4)) rtol = 1.0e-12
    end
    # an isotropic matrix written as a plain tensor
    iso = _man_one(TensISO{3}(1.0), Ellipsoid(1.0, 1.0, 0.5), TensISO{3}(4.0), Ellipsoid(2.0, 2.0, 1.0))
    plain_matrix = _man_one(Tens(Matrix(1.0I, 3, 3)), Ellipsoid(1.0, 1.0, 0.5), TensISO{3}(4.0), Ellipsoid(2.0, 2.0, 1.0))
    @test _man_K(plain_matrix, MultipoleExpansion(; nmax = 3)) ≈ _man_K(iso, MultipoleExpansion(; nmax = 3)) rtol = 1.0e-12
end

@testset "MEM anisotropic — Kushch & Sevostianov (2014), Table 5" begin
    # spheroids of semi-axes (1, 1, e), conductivity 10 k₁₁, in a matrix of
    # conductivities k₁₁ = 1 and k₃₃ = κ about e₃; periods proportional to the
    # semi-axes; ϖ = (k*₃₃/κ)/(k*₁₁/1)
    ϖ(e, κ, c) = begin
        semi = (1.0, 1.0, e)
        asm = ParticleAssembly(; boundary = PeriodicBox(cbrt(4π / 3 / c) .* semi))
        add_matrix!(asm, Dict(:K => TensTI{2}(1.0, κ, (0.0, 0.0, 1.0))))
        add_particle!(asm, :p, (0.0, 0.0, 0.0), Ellipsoid(semi...), Dict(:K => TensISO{3}(10.0)))
        k = diag(_man_K(asm, MultipoleExpansion(; nmax = 6)))
        (k[3] / κ) / k[1]
    end
    rows = JSON.parsefile(_MAN_LIT)["tables"]["anisotropy_ti"]
    # a sphere (e = 0.5, κ = 0.25), an oblate (1, 4) and a prolate spheroid (2, 0.5) once mapped
    for (e, κ) in ((0.5, 0.25), (1.0, 4.0), (2.0, 0.5)), c in ("0.15", "0.30")
        row = only(filter(r -> r["aspect_ratio"] == e && r["matrix_anisotropy"] == κ, rows))
        @test ϖ(e, κ, parse(Float64, c)) ≈ row["c_$c"] atol = 6.0e-4
    end
end

@testset "MEM anisotropic — derivatives" begin
    # with respect to one principal conductivity of an anisotropic spheroid in
    # a domain of its shape: Mori-Tanaka, differentiated itself
    Q = _man_rotation(0.4)
    principal(scheme, x) = _man_K(_man_one(TensISO{3}(1.0), Ellipsoid(1.0, 1.0, 0.5), Tens(Q * Diagonal([x, 2.0, 8.0]) * transpose(Q)), Ellipsoid(2.0, 2.0, 1.0)), scheme)
    @test _man_derivative(x -> principal(MultipoleExpansion(; nmax = 2), x), 5.0) ≈ _man_derivative(x -> principal(MoriTanaka(), x), 5.0) rtol = 1.0e-11
    # with respect to a semi-axis of an anisotropic ellipsoid in a domain of its
    # shape, and to the conductivity of the matrix around it: Mori-Tanaka,
    # differentiated itself
    P = Tens(Q * Diagonal([5.0, 2.0, 8.0]) * transpose(Q))
    for i in (1, 3)
        semi(x) = ntuple(j -> (1.5, 1.0, 0.5)[j] + (i == j) * x, 3)
        own(scheme, x) = _man_K(_man_one(TensISO{3}(1.0), Ellipsoid(semi(x)...), P, Ellipsoid((2 .* semi(x))...)), scheme)
        @test _man_derivative(x -> own(MultipoleExpansion(; nmax = 2), x), 0.0) ≈ _man_derivative(x -> own(MoriTanaka(), x), 0.0) rtol = 1.0e-10
    end
    around(scheme, k₀) = _man_K(_man_one(TensISO{3}(k₀), Ellipsoid(1.5, 1.0, 0.5), P, Ellipsoid(3.0, 2.0, 1.0)), scheme)
    @test _man_derivative(k₀ -> around(MultipoleExpansion(; nmax = 2), k₀), 1.0) ≈ _man_derivative(k₀ -> around(MoriTanaka(), k₀), 1.0) rtol = 1.0e-11
    # with respect to the axis of an anisotropic spheroid and to the radius of
    # an anisotropic sphere (in a ball, whose fraction it changes)
    spheroid(scheme, x) = _man_K(_man_one(TensISO{3}(1.0), Ellipsoid(1.0, 1.0, 0.5 + x), P, Ellipsoid(2.0, 2.0, 1.0 + 2x)), scheme)
    @test _man_derivative(x -> spheroid(MultipoleExpansion(; nmax = 2), x), 0.0) ≈ _man_derivative(x -> spheroid(MoriTanaka(), x), 0.0) rtol = 1.0e-11
    ball(scheme, x) = _man_K(_man_one(TensISO{3}(1.0), Sphere(1.0 + x), P, Sphere(2.0)), scheme)
    @test _man_derivative(x -> ball(MultipoleExpansion(; nmax = 2), x), 0.0) ≈ _man_derivative(x -> ball(MoriTanaka(), x), 0.0) rtol = 1.0e-11
    # the radius of an anisotropic sphere next to another one. Every number
    # carries the dual of one tag, `s(:q)` stretching the quantity q: K is
    # unchanged when every length is multiplied by λ, so that the derivative
    # along the radius balances the derivative along all the other lengths
    function kr(s)
        Ps = Tens(Q * Diagonal([5.0, 2.0, 8.0] .* s(:k₁)) * transpose(Q))
        asm = ParticleAssembly(; boundary = MixedBC(8.0 * s(:L)))
        add_matrix!(asm, Dict(:K => TensISO{3}(s(:k₀))))
        add_particle!(asm, :a, (0.0, 0.0, 0.0) .* s(:xa), Sphere(s(:ra)), Dict(:K => Ps))
        add_particle!(asm, :b, (0.2 * s(:xb), 0.1 * s(:yb), 2.3 * s(:zb)), Sphere(s(:rb)), Dict(:K => Ps))
        return _man_K(asm, MultipoleExpansion(; nmax = 2))
    end
    @test euler_residual(kr, _MAN_TAG, (:ra,), (:xa, :rb, :xb, :yb, :zb, :L)) ≤ 1.0e-13
    # with respect to the anisotropy of the matrix, which sets the shapes of
    # the particles once mapped: a sphere in a transversely isotropic matrix and
    # an anisotropic ellipsoid in an orthotropic one, each against Mori-Tanaka
    # differentiated itself, and a periodic cell, whose conductivity is
    # homogeneous of degree 1 in the conductivities
    in_ti(scheme, κ) = _man_K(_man_one(TensTI{2}(1.0, κ, (0.0, 0.0, 1.0)), Sphere(), TensISO{3}(10.0), Sphere(2.0)), scheme)
    @test _man_derivative(κ -> in_ti(MultipoleExpansion(; nmax = 2), κ), 4.0) ≈ _man_derivative(κ -> in_ti(MoriTanaka(), κ), 4.0) rtol = 1.0e-11
    in_ortho(scheme, κ) = _man_K(_man_one(Tens(Matrix(Diagonal([1.0, κ, 3.0]))), Ellipsoid(1.5, 1.0, 0.5), P, Ellipsoid(3.0, 2.0, 1.0)), scheme)
    @test _man_derivative(κ -> in_ortho(MultipoleExpansion(; nmax = 2), κ), 2.0) ≈ _man_derivative(κ -> in_ortho(MoriTanaka(), κ), 2.0) rtol = 1.0e-11
    # K(λk₀, λκ, λk₁) = λK: κ ∂K/∂κ = K minus the derivative along the other
    # conductivities, taken by another seed
    function cell(s)
        asm = ParticleAssembly(; boundary = PeriodicBox(2.5 * s(:L)))
        add_matrix!(asm, Dict(:K => TensTI{2}(s(:k₀), 0.5 * s(:κ), (0.0, 0.0, 1.0))))
        add_particle!(asm, :p, (0.0, 0.0, 0.0) .* s(:L), Sphere(s(:L)), Dict(:K => TensISO{3}(10.0 * s(:k₁))))
        return _man_K(asm, MultipoleExpansion(; nmax = 3))
    end
    @test euler_residual(cell, _MAN_TAG, (:κ,), (:k₀, :k₁); degree = 1) ≤ 1.0e-13
    # with respect to a position in an anisotropic matrix, two anisotropic
    # spheres: the lengths multiplied by λ, and both spheres shifted along e₃
    function kz(s)
        asm = ParticleAssembly(; boundary = MixedBC(8.0 * s(:L)))
        add_matrix!(asm, Dict(:K => TensTI{2}(s(:k₀), 2.0 * s(:k₀), (0.0, 0.0, 1.0))))
        add_particle!(asm, :a, (0.0 * s(:xa), 0.0 * s(:xa), s(:tza) - 1), Sphere(s(:ra)), Dict(:K => Tens(Q * Diagonal([5.0, 2.0, 8.0] .* s(:k₀)) * transpose(Q))))
        add_particle!(asm, :b, (0.2 * s(:xb), 0.0 * s(:xb), 3.0 * s(:zb) + s(:tzb) - 1), Sphere(s(:rb)), Dict(:K => TensISO{3}(6.0 * s(:k₀))))
        return _man_K(asm, MultipoleExpansion(; nmax = 2))
    end
    @test euler_residual(kz, _MAN_TAG, (:zb,), (:xa, :ra, :rb, :xb, :L)) ≤ 1.0e-13
    @test translation_residual(kz, _MAN_TAG, :tza, :tzb) ≤ 1.0e-14
end

@testset "MEM anisotropic — refusals" begin
    TI = TensTI{2}(1.0, 2.0, (0.0, 0.0, 1.0))
    one_in(K₀, shape, P = TensISO{3}(5.0)) = _man_one(K₀, shape, P, Sphere(3.0))
    # a matrix not orthotropic in the axes of the assembly
    tilted_matrix = TensTI{2}(1.0, 2.0, (0.0, sin(0.3), cos(0.3)))
    @test_throws ArgumentError homogenize(one_in(tilted_matrix, Sphere()), MultipoleExpansion(), :K)
    # a symbolic matrix: its anisotropy sets shapes that are compared
    Symbolics.@variables κ
    @test_throws ArgumentError MeanFieldHomogenization.Assemblies._mem_affine(Tens([1.0 0 0; 0 1.0 0; 0 0 κ]))
    # a rotated ellipsoid, an interface, a layered sphere in an anisotropic matrix
    @test_throws ArgumentError homogenize(one_in(TI, Ellipsoid(1.0, 0.5, 0.5, _man_rotation(0.3))), MultipoleExpansion(), :K)
    @test_throws ArgumentError homogenize(one_in(TI, InterfacedEllipsoid(1.5, 1.0, 0.5, KapitzaInterface(0.5))), MultipoleExpansion(), :K)
    layered = ParticleAssembly(; boundary = MixedBC(3.0))
    add_matrix!(layered, Dict(:K => TI))
    add_particle!(layered, :p, (0.0, 0.0, 0.0), LayeredSphere((0.5, 1.0), (TensISO{3}(5.0), TensISO{3}(2.0))), Dict{Symbol, Any}())
    @test_throws ArgumentError homogenize(layered, MultipoleExpansion(), :K)
    # an anisotropic ellipsoid behind an interface; a layered sphere among anisotropic ones
    aniso = Tens(Matrix(Diagonal([5.0, 2.0, 8.0])))
    @test_throws ArgumentError homogenize(
        one_in(TensISO{3}(1.0), InterfacedEllipsoid(1.5, 1.0, 0.5, KapitzaInterface(0.5)), aniso), MultipoleExpansion(), :K
    )
    mixed = ParticleAssembly(; boundary = MixedBC(6.0))
    add_matrix!(mixed, Dict(:K => TensISO{3}(1.0)))
    add_particle!(mixed, :a, (0.0, 0.0, 0.0), Sphere(), Dict(:K => aniso))
    add_particle!(mixed, :b, (3.0, 0.0, 0.0), LayeredSphere((0.5, 1.0), (TensISO{3}(5.0), TensISO{3}(2.0))), Dict{Symbol, Any}())
    @test_throws ArgumentError homogenize(mixed, MultipoleExpansion(), :K)
end

@testset "MEM anisotropic — a sphere beyond degree 10" begin
    # The scale of the sphere holds (n + |m|)!, which overflowed the integers
    # from nmax = 11 on. One particle is Mori-Tanaka at every degree.
    Q = _man_rotation(0.4)
    asm = _man_one(TensISO{3}(1.0), Sphere(), Tens(Q * Diagonal([5.0, 2.0, 8.0]) * transpose(Q)), Sphere(2.0))
    for nmax in (10, 11, 13)
        @test _man_K(asm, MultipoleExpansion(; nmax)) ≈ _man_K(asm, MoriTanaka()) rtol = 1.0e-12
    end
    # Two anisotropic spheres: the estimate has converged in the degree.
    pair = ParticleAssembly(; boundary = MixedBC(Sphere(3.0)))
    add_matrix!(pair, Dict(:K => TensISO{3}(1.0)))
    add_particle!(pair, :p, (-1.1, 0.0, 0.0), Sphere(), Dict(:K => Tens(Q * Diagonal([5.0, 2.0, 8.0]) * transpose(Q))))
    add_particle!(pair, :q, (1.1, 0.0, 0.0), Sphere(), Dict(:K => Tens(Matrix(Diagonal([0.2, 3.0, 1.5])))))
    @test _man_K(pair, MultipoleExpansion(; nmax = 12)) ≈ _man_K(pair, MultipoleExpansion(; nmax = 10)) rtol = 2.0e-4
end

@testset "MEM anisotropic — extended precision" begin
    setprecision(BigFloat, 256) do
        Q = Matrix(qr(big.(_man_rotation(0.4))).Q)       # orthogonal at the precision of the numbers
        K₁ = Q * Diagonal(big.([5.0, 2.0, 8.0])) * transpose(Q)
        iso, R = TensISO{3}(big"1.0"), big"2.0"
        # an anisotropic sphere in a ball: Maxwell's estimate in closed form,
        # with the contribution f (K₁ − 𝟏)(𝟏 + (K₁ − 𝟏)/3)⁻¹ of the sphere
        Σ = (K₁ - I) * inv(I + (K₁ - I) / 3) / R^3
        asm = _man_one(iso, Sphere(big"1.0"), Tens(K₁), Sphere(R))
        @test _man_K(asm, MultipoleExpansion(; nmax = 2)) ≈ I + Σ * inv(I - Σ / 3) rtol = 1.0e-70
        # an anisotropic spheroid in a domain of its shape: Mori-Tanaka at the same precision
        asm = _man_one(iso, Ellipsoid(big"1.0", big"1.0", big"0.5"), Tens(K₁), Ellipsoid(big"2.0", big"2.0", big"1.0"))
        @test _man_K(asm, MultipoleExpansion(; nmax = 2)) ≈ _man_K(asm, MoriTanaka()) rtol = 1.0e-70
        # a second particle next to it: held to the rule of the pairs
        add_particle!(asm, :q, (big"0.0", big"0.0", big"1.2"), Ellipsoid(big"0.5", big"0.5", big"0.2"), Dict(:K => Tens(K₁)))
        @test_throws ArgumentError homogenize(asm, MultipoleExpansion(; nmax = 1), :K)
    end
    # a sphere in a transversely isotropic matrix: the digits gained from 256 to 512 bits
    in_ti(bits) = setprecision(BigFloat, bits) do
        _man_K(_man_one(TensTI{2}(big"1.0", big"4.0", (0.0, 0.0, 1.0)), Sphere(big"1.0"), TensISO{3}(big"10.0"), Sphere(big"2.0")), MultipoleExpansion(; nmax = 2))
    end
    @test in_ti(256) ≈ in_ti(512) rtol = 1.0e-70
    @test Float64.(in_ti(256)) ≈ _man_K(_man_one(TensTI{2}(1.0, 4.0, (0.0, 0.0, 1.0)), Sphere(), TensISO{3}(10.0), Sphere(2.0)), MoriTanaka()) rtol = 1.0e-12
end
