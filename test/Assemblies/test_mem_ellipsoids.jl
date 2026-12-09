using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using JSON
import Symbolics
isdefined(@__MODULE__, :rotate4) || include(joinpath(@__DIR__, "..", "common.jl"))

# =============================================================================
#  Multipole expansion method — conduction of assemblies of ellipsoids.
#
#  References: one ellipsoid in a domain of its own shape is Mori-Tanaka at any
#  degree; the Maxwell estimates of an ellipsoid with a Kapitza interface and
#  the translation coefficients of Kushch (2020), Tables 2 and 3; the near and
#  far translations against each other; one lattice described by two cells.
#  The derivatives with respect to the semi-axes are those of the Maxwell and
#  Mori-Tanaka estimates, built on Eshelby's solution and differentiated
#  themselves; in extended precision, Mori-Tanaka carried at the same precision.
# =============================================================================

const _MEL = MeanFieldHomogenization.Assemblies
const _MEL_K0 = Dict(:K => TensISO{3}(1.0))
_mel_lit() = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "kushch2020.json"))
_mel_k(asm, nmax) = diag(canonical_components(homogenize(asm, MultipoleExpansion(; nmax), :K)))
# One tag for the derivatives: each closure handed to `ForwardDiff.derivative`
# compiles the whole expansion again for its own tag.
const _MEL_TAG = typeof(ForwardDiff.Tag(_mel_k, Float64))
_mel_derivative(f, x) = ForwardDiff.partials.(f(ForwardDiff.Dual{_MEL_TAG}(x, one(x))), 1)

# The assemblies whose derivatives no closed form gives, every number carrying
# the dual of `_MEL_TAG`: `s(:q)` stretches the quantity q (see `DualSeeds`),
# `s(:tz…) - 1` shifts a center along e₃. The Kapitza resistance ρ, a length
# over a conductivity, is stretched as a length by `s(:ρℓ)` and divided as a
# conductivity by `s(:ρk)`.
function _mel_interfaced(s)
    semi = (1.5 * s(:a1), 1.0 * s(:a2), 0.5 * s(:a3))
    asm = ParticleAssembly(; boundary = MixedBC(Ellipsoid(((1.5, 1.0, 0.5) ./ cbrt(0.3) .* s(:L))...)))
    add_matrix!(asm, Dict(:K => TensISO{3}(s(:k₀))))
    particle = InterfacedEllipsoid(semi..., KapitzaInterface(0.5 * s(:ρℓ) / s(:ρk)))
    add_particle!(asm, :p, (0.0, 0.0, 0.0) .* s(:L), particle, Dict(:K => TensISO{3}(7.0 * s(:k₁))))
    return _mel_k(asm, 2)
end
function _mel_pair(s, z)
    asm = ParticleAssembly(; boundary = MixedBC(12.0 * s(:L)))
    add_matrix!(asm, Dict(:K => TensISO{3}(s(:k₀))))
    add_particle!(asm, :a, (0.0 * s(:xa), 0.0 * s(:xa), s(:tza) - 1), Ellipsoid(1.5 * s(:a1), 1.0 * s(:a2), 0.5 * s(:a3)), Dict(:K => TensISO{3}(20.0 * s(:k₁))))
    add_particle!(asm, :b, (0.2 * s(:xb), 0.1 * s(:yb), z * s(:zb) + s(:tzb) - 1), Ellipsoid(1.5 * s(:b1), 1.0 * s(:b2), 0.5 * s(:b3)), Dict(:K => TensISO{3}(20.0 * s(:k₁))))
    return _mel_k(asm, 2)
end

@testset "MEM ellipsoids — one ellipsoid is Mori-Tanaka at any degree" begin
    # the last two elongated, where the Lamé functions of the second kind vary
    # sharply near the surface
    for (semi, k₁) in (((1.5, 1.0, 0.5), 10.0), ((0.5, 1.5, 1.0), 4.0), ((3.0, 1.0, 0.3), 5.0), ((10.0, 9.0, 0.1), 5.0)), nmax in (1, 3)
        asm = ParticleAssembly(; boundary = MixedBC(Ellipsoid((semi ./ cbrt(0.5))...)))
        add_matrix!(asm, _MEL_K0)
        add_particle!(asm, :p, (0.0, 0.0, 0.0), Ellipsoid(semi...), Dict(:K => TensISO{3}(k₁)))
        @test _mel_k(asm, nmax) ≈ diag(canonical_components(homogenize(asm, MoriTanaka(), :K))) rtol = 1.0e-11
    end
end

@testset "MEM ellipsoids — Kapitza interface, Kushch (2020), Table 2" begin
    lit = _mel_lit()
    semi = Tuple(lit["quantities"]["semi_axes"]["value"])
    c = lit["quantities"]["fraction"]["value"]
    k₁ = lit["quantities"]["contrast"]["value"]
    for row in lit["tables"]["maxwell_kapitza"]
        row["nmax"] ≤ 3 || continue
        for (key, hc) in (("hc_1e-4", 1.0e-4), ("hc_1", 1.0), ("hc_1e4", 1.0e4))
            asm = ParticleAssembly(; boundary = MixedBC(Ellipsoid((semi ./ cbrt(c))...)))
            add_matrix!(asm, _MEL_K0)
            add_particle!(asm, :p, (0.0, 0.0, 0.0), InterfacedEllipsoid(semi..., KapitzaInterface(1 / hc)), Dict(:K => TensISO{3}(k₁)))
            @test _mel_k(asm, row["nmax"])[1] ≈ row[key] atol = 1.0e-7
        end
    end
    # a perfect interface carried by the type is the plain ellipsoid
    plain = ParticleAssembly(; boundary = MixedBC(Ellipsoid((semi ./ cbrt(c))...)))
    add_matrix!(plain, _MEL_K0)
    add_particle!(plain, :p, (0.0, 0.0, 0.0), Ellipsoid(semi...), Dict(:K => TensISO{3}(k₁)))
    carried = ParticleAssembly(; boundary = MixedBC(Ellipsoid((semi ./ cbrt(c))...)))
    add_matrix!(carried, _MEL_K0)
    add_particle!(carried, :p, (0.0, 0.0, 0.0), InterfacedEllipsoid(semi..., PerfectInterface{Float64}()), Dict(:K => TensISO{3}(k₁)))
    @test _mel_k(carried, 2) ≈ _mel_k(plain, 2) rtol = 1.0e-13
end

@testset "MEM ellipsoids — translation, Kushch (2020), Table 3" begin
    lit = _mel_lit()
    semi = Tuple(lit["quantities"]["semi_axes"]["value"])
    d = _MEL._mem_ellipsoid_data(semi, 2.0, 7, true)
    # the Lamé functions are stored in the number type of the chart
    @test isconcretetype(eltype(d.lame))
    i₁, i₇ = _MEL._mem_index(1, -1), _MEL._mem_index(7, -7)   # the first harmonic of the degrees 1 and 7
    for row in lit["tables"]["translation"]
        R = [0.0, 0.0, row["alpha_over_a1"] * semi[1]]
        η = _MEL._mem_eta_near(d, d, R, 7)
        # Kushch's η_nmkl: receiver (n, m) first, sender (k, l) second
        @test real(η[i₁, i₁]) ≈ row["eta_1111"] rtol = 2.0e-5
        @test real(η[i₁, i₇]) ≈ row["eta_1171"] rtol = 2.0e-5
        @test real(η[i₇, i₇]) ≈ row["eta_7171"] rtol = 2.0e-5
    end
    # the far form, through the spherical harmonics, agrees beyond the threshold
    for R in ([0.3, -0.2, 7.5], [6.0, 5.0, 1.0])
        near = _MEL._mem_eta_near(d, d, R, 7)
        far = _MEL._mem_eta_far(d, d, irregular_solid_harmonics(R, _MEL._mem_far_degree(d, 7)), 7)
        @test norm(far - near) ≤ 1.0e-8 * norm(near)
    end
end

@testset "MEM ellipsoids — periodic cells and finite pairs" begin
    P = Dict(:K => TensISO{3}(20.0))
    semi = (1.5, 1.0, 0.5)
    s = cbrt(0.3 * 6 / (4π / 3 * prod(semi)))
    one_cell = ParticleAssembly(; boundary = PeriodicBox((3.0, 2.0, 1.0)))
    add_matrix!(one_cell, _MEL_K0)
    add_particle!(one_cell, :p, (0.0, 0.0, 0.0), Ellipsoid((s .* semi)...), P)
    two_cells = ParticleAssembly(; boundary = PeriodicBox((3.0, 2.0, 2.0)))
    add_matrix!(two_cells, _MEL_K0)
    for k in 0:1
        add_particle!(two_cells, Symbol(:p, k), (0.1, -0.2, 1.0k + 0.05), Ellipsoid((s .* semi)...), P)
    end
    @test _mel_k(two_cells, 2) ≈ _mel_k(one_cell, 2) rtol = 1.0e-9
    # a finite pair, near and far
    pair(z) = begin
        asm = ParticleAssembly(; boundary = MixedBC(12.0))
        add_matrix!(asm, _MEL_K0)
        add_particle!(asm, :a, (0.0, 0.0, 0.0), Ellipsoid(semi...), P)
        add_particle!(asm, :b, (0.0, 0.0, z), Ellipsoid(semi...), P)
        _mel_k(asm, 2)
    end
    # closer along e₃: more conducting along e₃, less across, the pair shielding itself
    @test pair(1.2)[3] > pair(8.0)[3]
    @test pair(1.2)[1] < pair(8.0)[1]
    @test pair(8.0) ≈ pair(8.0 + 1.0e-9) rtol = 1.0e-8
end

@testset "MEM ellipsoids — derivative and refusals" begin
    semi = (1.5, 1.0, 0.5)
    # with respect to the conductivity of an ellipsoid with a Kapitza interface:
    # K(λk₀, λk₁, ρ/λ) = λK, so that k₁ ∂K/∂k₁ = K − k₀ ∂K/∂k₀ + ρ ∂K/∂ρ, the
    # latter taken by another seed
    @test euler_residual(_mel_interfaced, _MEL_TAG, (:k₁,), (:k₀, :ρk); degree = 1) ≤ 1.0e-13
    # with respect to the Kapitza resistance: K is unchanged when the lengths,
    # ρ among them, are multiplied by λ, and the same homogeneity in the
    # conductivities, ρ divided by λ, constrains it a second time
    @test euler_residual(_mel_interfaced, _MEL_TAG, (:ρℓ,), (:a1, :a2, :a3, :L)) ≤ 1.0e-13
    @test euler_residual(_mel_interfaced, _MEL_TAG, (:ρk,), (:k₀, :k₁); degree = 1) ≤ 1.0e-13
    base() = (a = ParticleAssembly(; boundary = MixedBC(6.0)); add_matrix!(a, _MEL_K0); a)
    tilted = base()
    add_particle!(tilted, :p, (0.0, 0.0, 0.0), Ellipsoid(1.5, 1.0, 0.5, [0.0 -1.0 0.0; 1.0 0.0 0.0; 0.0 0.0 1.0] * [cos(0.3) 0 sin(0.3); 0 1 0; -sin(0.3) 0 cos(0.3)]), Dict(:K => TensISO{3}(5.0)))
    @test_throws ArgumentError homogenize(tilted, MultipoleExpansion(), :K)
    crossed = base()
    add_particle!(crossed, :a, (0.0, 0.0, 0.0), Ellipsoid(1.5, 1.0, 0.5), Dict(:K => TensISO{3}(5.0)))
    add_particle!(crossed, :b, (4.0, 0.0, 0.0), Ellipsoid(1.0, 1.5, 0.5), Dict(:K => TensISO{3}(5.0)))
    @test_throws ArgumentError homogenize(crossed, MultipoleExpansion(), :K)
    mixed = base()
    add_particle!(mixed, :a, (0.0, 0.0, 0.0), Ellipsoid(1.5, 1.0, 0.5), Dict(:K => TensISO{3}(5.0)))
    add_particle!(mixed, :b, (4.0, 0.0, 0.0), Sphere(0.5), Dict(:K => TensISO{3}(5.0)))
    @test_throws ArgumentError homogenize(mixed, MultipoleExpansion(), :K)
    for intf in (SurfaceConductiveInterface(1.0), SpringInterface(1.0, 1.0))
        bad = base()
        add_particle!(bad, :p, (0.0, 0.0, 0.0), InterfacedEllipsoid(1.5, 1.0, 0.5, intf), Dict(:K => TensISO{3}(5.0)))
        @test_throws ArgumentError homogenize(bad, MultipoleExpansion(), :K)
    end
    interfaced = base()
    add_particle!(interfaced, :p, (0.0, 0.0, 0.0), InterfacedEllipsoid(1.5, 1.0, 0.5, KapitzaInterface(0.5)), Dict(:K => TensISO{3}(5.0)))
    @test_throws ArgumentError homogenize(interfaced, MoriTanaka(), :K)
    @test_throws ArgumentError homogenize(interfaced, ClusterModel(), :K)
    @test_throws ArgumentError InterfacedEllipsoid(1.5, 1.0, 0.0, KapitzaInterface(0.5))
    # symbolic semi-axes: they are ordered, and the Lamé functions sorted by value
    Symbolics.@variables a b c
    @test_throws ArgumentError _MEL._mem_ellipsoid_axes(Ellipsoid(a, b, c), :p)
    # with respect to a position: the lengths multiplied by λ, and both
    # ellipsoids shifted along e₃
    near(s) = _mel_pair(s, 1.6)
    @test euler_residual(near, _MEL_TAG, (:zb,), (:a1, :a2, :a3, :b1, :b2, :b3, :xa, :xb, :yb, :L)) ≤ 1.0e-13
    @test translation_residual(near, _MEL_TAG, :tza, :tzb) ≤ 1.0e-14
    @test MeanFieldHomogenization.Core.dimension(InterfacedEllipsoid(1.5, 1.0, 0.5, KapitzaInterface(0.5))) == 3
    @test assembly_volume(interfaced) ≈ 4π * 6.0^3 / 3
end

# One ellipsoid in a ball of radius R, and the Maxwell estimate of the RVE of
# the same fraction (Eshelby's solution): the reference on which the
# derivatives with respect to the semi-axes are taken.
function _mel_ball(semi, k₁; R = 4.0, nmax = 2)
    asm = ParticleAssembly(; boundary = MixedBC(R))
    add_matrix!(asm, _MEL_K0)
    add_particle!(asm, :p, (0.0, 0.0, 0.0), Ellipsoid(semi...), Dict(:K => TensISO{3}(k₁)))
    return _mel_k(asm, nmax)
end
function _mel_maxwell(semi, k₁; R = 4.0)
    rve = RVE(; distribution_shape = Sphere())
    add_phase!(rve, :M, Sphere(), _MEL_K0; fraction = :rest)
    add_phase!(rve, :I, Ellipsoid(semi...), Dict(:K => TensISO{3}(k₁)); fraction = prod(semi) / R^3)
    return diag(canonical_components(homogenize(rve, Maxwell(), :K)))
end
# the semi-axis i moved by x
_mel_moved(semi, i, x) = ntuple(j -> semi[j] + (i == j) * x, 3)

@testset "MEM ellipsoids — semi-axes carrying a derivative" begin
    semi = (1.5, 1.0, 0.5)
    # each semi-axis in turn, the axes of the assembly ordered by size or not
    for s in (semi, (0.5, 1.5, 1.0)), i in 1:3
        @test _mel_derivative(x -> _mel_ball(_mel_moved(s, i, x), 10.0), 0.0) ≈
            _mel_derivative(x -> _mel_maxwell(_mel_moved(s, i, x), 10.0), 0.0) rtol = 1.0e-11
    end
    # the values are those of plain semi-axes
    carried = _mel_ball(_mel_moved(semi, 1, ForwardDiff.Dual{_MEL_TAG}(0.0, 1.0)), 10.0; nmax = 3)
    @test ForwardDiff.value.(carried) ≈ _mel_ball(semi, 10.0; nmax = 3) rtol = 1.0e-14
    # a second derivative, in one semi-axis: dual numbers of two levels through the Lamé functions
    @test ForwardDiff.derivative(y -> ForwardDiff.derivative(x -> _mel_ball(_mel_moved(semi, 1, x), 10.0), y), 0.0) ≈
        ForwardDiff.derivative(y -> ForwardDiff.derivative(x -> _mel_maxwell(_mel_moved(semi, 1, x), 10.0), y), 0.0) rtol = 1.0e-10
    # two semi-axes equal in value whose derivatives differ: neither an
    # ellipsoid nor the spheroid the values describe
    @test_throws ArgumentError _mel_derivative(x -> _mel_ball((x, 1.0, 0.5), 10.0), 1.0)
    # what has no closed form: a Kapitza interface, a pair in its near and far
    # forms, a periodic cell. K is unchanged when every length is multiplied by
    # λ (the Kapitza resistance, the domain and the periods included), so that
    # the derivative along the first semi-axis balances the derivative along
    # all the other lengths
    @test euler_residual(_mel_interfaced, _MEL_TAG, (:a1,), (:a2, :a3, :L, :ρℓ)) ≤ 1.0e-13
    for z in (1.6, 8.0)
        @test euler_residual(s -> _mel_pair(s, z), _MEL_TAG, (:a1,), (:a2, :a3, :b1, :b2, :b3, :xa, :xb, :yb, :zb, :L)) ≤ 1.0e-13
    end
    function cell(s)
        asm = ParticleAssembly(; boundary = PeriodicBox((3.0, 2.0, 1.0) .* s(:L)))
        add_matrix!(asm, Dict(:K => TensISO{3}(s(:k₀))))
        add_particle!(asm, :p, (0.0, 0.0, 0.0) .* s(:L), Ellipsoid(0.9 * s(:a1), 0.6 * s(:a2), 0.3 * s(:a3)), Dict(:K => TensISO{3}(20.0 * s(:k₁))))
        return _mel_k(asm, 2)
    end
    @test euler_residual(cell, _MEL_TAG, (:a3,), (:a1, :a2, :L)) ≤ 1.0e-13
    # the data of an ellipsoid are inferred, with plain and with dual semi-axes
    @test (@inferred _MEL._mem_ellipsoid_data(semi, 2.0, 2, true)) isa _MEL._MemEllipsoid
    @test (@inferred _MEL._mem_ellipsoid_data((ForwardDiff.Dual{_MEL_TAG}(1.5, 1.0), 1.0, 0.5), 2.0, 2, false)) isa _MEL._MemEllipsoid
end

@testset "MEM ellipsoids — extended precision" begin
    big_cell(particle, P; boundary = MixedBC(Ellipsoid(big"3.0", big"2.0", big"1.0")), copies = 1) = begin
        asm = ParticleAssembly(; boundary)
        add_matrix!(asm, Dict(:K => TensISO{3}(big"1.0")))
        for k in 1:copies
            add_particle!(asm, Symbol(:p, k), (big"0.0", big"0.0", 4 * big(k - 1)), particle, Dict(:K => P))
        end
        asm
    end
    setprecision(BigFloat, 256) do
        ellipsoid = Ellipsoid(big"1.5", big"1.0", big"0.5")
        # one perfectly bonded ellipsoid in a domain of its shape is Mori-Tanaka,
        # carried at the same precision: 62 digits at 256 bits (77 digits)
        asm = big_cell(ellipsoid, TensISO{3}(big"10.0"))
        for nmax in (1, 3)
            k = _mel_k(asm, nmax)
            @test eltype(k) == BigFloat
            @test k ≈ diag(canonical_components(homogenize(asm, MoriTanaka(), :K))) rtol = 1.0e-60
        end
        # what reads the surface rule or a translation stays at the rounding of
        # Float64: refused rather than returned with digits it does not have
        @test_throws ArgumentError homogenize(big_cell(InterfacedEllipsoid(big"1.5", big"1.0", big"0.5", KapitzaInterface(big"0.5")), TensISO{3}(big"7.0")), MultipoleExpansion(), :K)
        @test_throws ArgumentError homogenize(big_cell(ellipsoid, Tens(Matrix(Diagonal(big.([5.0, 2.0, 8.0]))))), MultipoleExpansion(), :K)
        @test_throws ArgumentError homogenize(big_cell(ellipsoid, TensISO{3}(big"7.0"); boundary = MixedBC(big"12.0"), copies = 2), MultipoleExpansion(), :K)
        @test_throws ArgumentError homogenize(big_cell(ellipsoid, TensISO{3}(big"7.0"); boundary = PeriodicBox((big"4.0", big"3.0", big"2.0"))), MultipoleExpansion(), :K)
    end
    # semi-axes in single precision are taken in Float64
    single = ParticleAssembly(; boundary = MixedBC(6.0))
    add_matrix!(single, _MEL_K0)
    add_particle!(single, :p, (0.0, 0.0, 0.0), Ellipsoid(1.5f0, 1.0f0, 0.5f0), Dict(:K => TensISO{3}(5.0)))
    double = ParticleAssembly(; boundary = MixedBC(6.0))
    add_matrix!(double, _MEL_K0)
    add_particle!(double, :p, (0.0, 0.0, 0.0), Ellipsoid(1.5, 1.0, 0.5), Dict(:K => TensISO{3}(5.0)))
    @test _mel_k(single, 2) == _mel_k(double, 2)
end
