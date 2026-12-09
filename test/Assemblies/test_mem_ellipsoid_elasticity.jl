using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using JSON
isdefined(@__MODULE__, :rotate4) || include(joinpath(@__DIR__, "..", "common.jl"))

# =============================================================================
#  Multipole expansion method — assemblies of ellipsoids in elasticity.
#
#  References: one ellipsoid, perfectly bonded or empty, in a domain of its own
#  shape is Mori-Tanaka (Eshelby's solution); the Maxwell estimates with a
#  spring interface of Kushch (2019a), Table 5; the near and far forms of a
#  pair against each other.
# =============================================================================

_mee_iso(μ, ν) = TensISO{3}(2μ * (1 + ν) / (1 - 2ν), 2μ)
_mee_mandel(t) = TensND.mandel(t, TensND.CanonicalBasis{3, eltype(TensND.components(t))}())
_mee_C(asm, scheme) = _mee_mandel(homogenize(asm, scheme, :C))
const _MEE_C0 = _mee_iso(1.0, 0.3)
# One tag for the derivatives of the expansion: each closure handed to
# `ForwardDiff.derivative` would compile it again for a tag of its own.
const _MEE_TAG = typeof(ForwardDiff.Tag(_mee_C, Float64))

function _mee_one(particle, P; c = 0.5, semi = (1.5, 1.0, 0.5))
    asm = ParticleAssembly(; boundary = MixedBC(Ellipsoid((semi ./ cbrt(c))...)))
    add_matrix!(asm, Dict(:C => _MEE_C0))
    add_particle!(asm, :p, (0.0, 0.0, 0.0), particle, Dict(:C => P))
    return asm
end

@testset "MEM elastic ellipsoids — one ellipsoid is Mori-Tanaka" begin
    # an inclusion, a cavity, and the axes of the assembly not ordered by size
    for (semi, P) in (((1.5, 1.0, 0.5), _mee_iso(100.0, 0.2)), ((1.5, 1.0, 0.5), TensISO{3}(0.0, 0.0)), ((0.5, 1.5, 1.0), _mee_iso(5.0, 0.25)))
        asm = _mee_one(Ellipsoid(semi...), P; semi)
        @test _mee_C(asm, MultipoleExpansion(; nmax = 2)) ≈ _mee_C(asm, MoriTanaka()) rtol = 1.0e-9
    end
end

@testset "MEM elastic ellipsoids — spring interface, Kushch (2019a), Table 5" begin
    lit = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "kushch2019a.json"))
    q(k) = lit["quantities"][k]["value"]
    semi = Tuple(q("semi_axes"))
    keys = ("C1111" => (1, 1), "C2222" => (2, 2), "C3333" => (3, 3), "C2233" => (2, 3), "C1122" => (1, 2), "C2323" => (4, 4), "C1212" => (6, 6))
    for row in lit["tables"]["maxwell_spring"]
        row["D"] isa Number && row["D"] > 0 || continue
        # the stiffness D_n = D_t = D G₀ (G₀ = 1) recovers the table
        D = row["D"]
        asm = _mee_one(InterfacedEllipsoid(semi..., SpringInterface(D, D)), _mee_iso(q("mu_ratio"), q("nu1")); c = q("fraction"), semi)
        M = _mee_C(asm, MultipoleExpansion(; nmax = 8))
        for (key, (i, j)) in keys
            @test M[i, j] / (i > 3 ? 2 : 1) ≈ row[key] atol = 2.0e-4
        end
    end
end

@testset "MEM elastic ellipsoids — Maxwell estimate, Kushch (2019b), Table 2" begin
    lit = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "kushch2019b.json"))
    q(k) = lit["quantities"][k]["value"]
    semi = Tuple(q("semi_axes"))
    row = only(filter(r -> r["N"] == 1, lit["tables"]["cluster_maxwell"]))
    M = _mee_C(_mee_one(Ellipsoid(semi...), _mee_iso(q("mu_ratio"), q("nu1")); c = q("fraction"), semi), MultipoleExpansion(; nmax = 2))
    for (key, (i, j)) in ("C1111" => (1, 1), "C2222" => (2, 2), "C3333" => (3, 3), "C2233" => (2, 3), "C1212" => (6, 6))
        # printed with three decimals or four significant digits
        @test M[i, j] / (i > 3 ? 2 : 1) ≈ row[key] rtol = 1.0e-3
    end
end

@testset "MEM elastic ellipsoids — a pair, near and far" begin
    pair(z) = begin
        asm = ParticleAssembly(; boundary = MixedBC(20.0))
        add_matrix!(asm, Dict(:C => _MEE_C0))
        add_particle!(asm, :a, (0.0, 0.0, 0.0), Ellipsoid(1.5, 1.0, 0.5), Dict(:C => _mee_iso(10.0, 0.2)))
        add_particle!(asm, :b, (0.3, 0.0, z), Ellipsoid(1.5, 1.0, 0.5), Dict(:C => _mee_iso(10.0, 0.2)))
        _mee_C(asm, MultipoleExpansion(; nmax = 3))
    end
    # the near form below 2.5 times the sum of the focal distances h₂ = √2
    rn = 2.5 * 2 * sqrt(2.0)
    # the centers 0.3 apart across the axis: z of the threshold
    z = sqrt(rn^2 - 0.3^2)
    # the two forms truncate differently; they agree to that truncation
    @test pair(z - 1.0e-6) ≈ pair(z + 1.0e-6) rtol = 1.0e-7
end

@testset "MEM elastic ellipsoids — derivatives and refusals" begin
    semi = (1.5, 1.0, 0.5)
    derivative(f, x = 0.0) = ForwardDiff.partials.(f(ForwardDiff.Dual{_MEE_TAG}(x, one(x))), 1)
    # The assemblies whose derivatives no closed form gives carry the dual in
    # every number: `s(:q)` stretches the quantity q (see `DualSeeds`),
    # `s(:tz…) - 1` shifts a center along e₃.
    # With respect to the spring stiffness, a stiffness per unit length,
    # multiplied by `s(:Dk)` as a modulus and divided by `s(:Dℓ)` as the
    # inverse of a length: C(λ moduli) = λC, and C is unchanged when every
    # length is multiplied by λ, the spring stiffness divided by λ
    function sprung(s)
        D, a = 3.0 * s(:Dk) / s(:Dℓ), semi .* s(:L)
        asm = ParticleAssembly(; boundary = MixedBC(Ellipsoid((a ./ cbrt(0.5))...)))
        add_matrix!(asm, Dict(:C => s(:c₀) * _MEE_C0))
        add_particle!(asm, :p, (0.0, 0.0, 0.0) .* s(:L), InterfacedEllipsoid(a..., SpringInterface(D, 2D)), Dict(:C => _mee_iso(100.0 * s(:c₁), 0.2)))
        return _mee_C(asm, MultipoleExpansion(; nmax = 2))
    end
    # (the lengths to 1e-10 only, measured relative to the derivative along
    # the target: 3e-12 for one ellipsoid, whose Lamé functions of the second
    # kind are integrated to a tolerance that does not follow the scale, and
    # up to 1e-11 for the pairs below, whose derivative is 1e-4 of the
    # stiffness that the sum carries the rounding of)
    @test euler_residual(sprung, _MEE_TAG, (:Dk,), (:c₀, :c₁); degree = 1) ≤ 1.0e-13
    @test euler_residual(sprung, _MEE_TAG, (:Dℓ,), (:L,)) ≤ 1.0e-10
    # with respect to the shear modulus of the ellipsoid, alone in a domain of
    # its shape: Mori-Tanaka, differentiated itself
    sheared(scheme, μ₁) = _mee_C(_mee_one(Ellipsoid(semi...), _mee_iso(μ₁, 0.2)), scheme)
    @test derivative(μ₁ -> sheared(MultipoleExpansion(; nmax = 2), μ₁), 7.0) ≈ derivative(μ₁ -> sheared(MoriTanaka(), μ₁), 7.0) rtol = 1.0e-9
    # with respect to a position, near: the lengths multiplied by λ, and both
    # ellipsoids shifted along e₃
    function pair(s, z)
        asm = ParticleAssembly(; boundary = MixedBC(20.0 * s(:L)))
        add_matrix!(asm, Dict(:C => _MEE_C0))
        add_particle!(asm, :a, (0.0 * s(:xa), 0.0 * s(:xa), s(:tza) - 1), Ellipsoid(1.5 * s(:a1), 1.0 * s(:a2), 0.5 * s(:a3)), Dict(:C => _mee_iso(10.0, 0.2)))
        add_particle!(asm, :b, (0.2 * s(:xb), 0.0 * s(:xb), z * s(:zb) + s(:tzb) - 1), Ellipsoid(1.5 * s(:b1), 1.0 * s(:b2), 0.5 * s(:b3)), Dict(:C => _mee_iso(10.0, 0.2)))
        return _mee_C(asm, MultipoleExpansion(; nmax = 2))
    end
    lengths = (:a1, :a2, :a3, :b1, :b2, :b3, :xa, :xb, :zb, :L)
    near(s) = pair(s, 1.4)
    @test euler_residual(near, _MEE_TAG, (:zb,), filter(!=(:zb), lengths)) ≤ 1.0e-10
    @test translation_residual(near, _MEE_TAG, :tza, :tzb) ≤ 1.0e-14
    # with respect to a semi-axis: one ellipsoid in a domain of its shape is
    # Mori-Tanaka, differentiated itself
    moved(i, x) = ntuple(j -> semi[j] + (i == j) * x, 3)
    for i in (1, 3)
        own(scheme, x) = _mee_C(_mee_one(Ellipsoid(moved(i, x)...), _mee_iso(100.0, 0.2); semi = moved(i, x)), scheme)
        @test derivative(x -> own(MultipoleExpansion(; nmax = 2), x)) ≈ derivative(x -> own(MoriTanaka(), x)) rtol = 1.0e-9
    end
    # and of a pair, near and far: the lengths multiplied by λ
    for z in (1.4, 9.0)
        @test euler_residual(s -> pair(s, z), _MEE_TAG, (:a2,), filter(!=(:a2), lengths)) ≤ 1.0e-10
    end
    # semi-axes in extended precision: the spherical form stops at the rounding of Float64
    precise = ParticleAssembly(; boundary = MixedBC(big"6.0"))
    add_matrix!(precise, Dict(:C => _mee_iso(big"1.0", big"0.3")))
    add_particle!(precise, :p, (big"0.0", big"0.0", big"0.0"), Ellipsoid(big"1.5", big"1.0", big"0.5"), Dict(:C => _mee_iso(big"10.0", big"0.2")))
    @test_throws ArgumentError homogenize(precise, MultipoleExpansion(; nmax = 2), :C)
    # a Kapitza interface, an anisotropic stiffness, ellipsoids oriented differently
    @test_throws ArgumentError homogenize(_mee_one(InterfacedEllipsoid(semi..., KapitzaInterface(1.0)), _mee_iso(10.0, 0.2)), MultipoleExpansion(), :C)
    @test_throws ArgumentError homogenize(_mee_one(Ellipsoid(semi...), TensTI{4}(10.0, 6.0, 8.0, 5.0, 2.0, (0.0, 0.0, 1.0))), MultipoleExpansion(), :C)
    crossed = ParticleAssembly(; boundary = MixedBC(20.0))
    add_matrix!(crossed, Dict(:C => _MEE_C0))
    add_particle!(crossed, :a, (0.0, 0.0, 0.0), Ellipsoid(1.5, 1.0, 0.5), Dict(:C => _mee_iso(10.0, 0.2)))
    add_particle!(crossed, :b, (5.0, 0.0, 0.0), Ellipsoid(1.0, 1.5, 0.5), Dict(:C => _mee_iso(10.0, 0.2)))
    @test_throws ArgumentError homogenize(crossed, MultipoleExpansion(), :C)
end
