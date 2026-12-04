using Test
using MeanFieldHomogenization
using TensND
using LinearAlgebra
isdefined(@__MODULE__, :rotate4) || include(joinpath(@__DIR__, "..", "common.jl"))

# =============================================================================
#  test_multiscale.jl — a `ParticleAssembly` inside the declarative multiscale
#  seam, in both directions.
#
#  The nesting machinery is generic: `Homogenized` resolves through
#  `cell_member_names` / `cell_container_property` / `cell_set_property`, which
#  an assembly implements like every other cell. These tests pin that it really
#  is generic, rather than working by accident on the two pre-existing cells.
#
#  Coverage:
#   1. Assembly as the INNER cell of an RVE — identical to the manual two-step.
#   2. Assembly as the OUTER cell, a particle being itself homogenized.
#   3. Three levels through an ANISOTROPIC intermediate: the cluster model on a
#      cubic array returns a cubic tensor, so chaining it at all requires the
#      anisotropic Green operator. This is the case that raised before
#      `Core/green_aniso.jl` landed.
#   4. `has_nested_property` introspection and the raw-vs-resolving accessors.
#   5. Nested sensitivity through the scales (`nested` lens on a modulus).
#   6. Lenses that do not apply to an assembly report why, and name the one
#      that does.
# =============================================================================

_Cf() = TensISO{3}(3 * 40.0, 2 * 25.0)

_idx(C) = components(C)[1, 2, 1, 2]

@testset "Multiscale — assembly as the inner cell of an RVE" begin
    inner = cubic_lattice(:sc, Dict(:C => _Cm()), Dict(:C => _Ci()); fraction = 0.3, cutoff = 2.0)
    outer = RVE()
    add_phase!(outer, :M, Ellipsoid(1.0), Dict(:C => Homogenized(inner, ClusterModel())); fraction = :rest)
    add_phase!(outer, :F, Ellipsoid(1.0), Dict(:C => _Cf()); fraction = 0.2)
    C_nested = components(homogenize(outer, MoriTanaka(), :C))

    # The same thing done by hand, in two steps.
    ref = RVE()
    add_phase!(ref, :M, Ellipsoid(1.0), Dict(:C => homogenize(inner, ClusterModel(), :C)); fraction = :rest)
    add_phase!(ref, :F, Ellipsoid(1.0), Dict(:C => _Cf()); fraction = 0.2)
    @test maximum(abs.(C_nested .- components(homogenize(ref, MoriTanaka(), :C)))) ≈ 0.0 atol = 1.0e-14
end

@testset "Multiscale — assembly as the outer cell" begin
    sub = RVE()
    add_phase!(sub, :S, Ellipsoid(1.0), Dict(:C => _Ci()); fraction = :rest)
    add_phase!(sub, :n, Ellipsoid(1.0), Dict(:C => _Cf()); fraction = 0.25)

    asm = ParticleAssembly(; boundary = PeriodicBox(1.0; cutoff = 2.0))
    add_matrix!(asm, Dict(:C => _Cm()))
    add_particle!(
        asm, :p1, (0.0, 0.0, 0.0), Ellipsoid(0.3),
        Dict(:C => Homogenized(sub, MoriTanaka()))
    )
    C_nested = components(homogenize(asm, ClusterModel(), :C))

    flat = ParticleAssembly(; boundary = PeriodicBox(1.0; cutoff = 2.0))
    add_matrix!(flat, Dict(:C => _Cm()))
    add_particle!(
        flat, :p1, (0.0, 0.0, 0.0), Ellipsoid(0.3),
        Dict(:C => homogenize(sub, MoriTanaka(), :C))
    )
    @test maximum(abs.(C_nested .- components(homogenize(flat, ClusterModel(), :C)))) ≈ 0.0 atol = 1.0e-14
end

@testset "Multiscale — three levels through an anisotropic intermediate" begin
    # The cluster model on a cubic array returns a *cubic* tensor, not an
    # isotropic one — the two shear constants differ. Using it as the reference
    # medium of a second assembly therefore exercises the anisotropic Green
    # operator; before it existed, this chain raised an `ArgumentError`.
    lvl1 = cubic_lattice(:sc, Dict(:C => _Cm()), Dict(:C => _Ci()); fraction = 0.2, cutoff = 1.5)
    C1 = components(homogenize(lvl1, ClusterModel(), :C))
    @test !isapprox(C1[1, 2, 1, 2], (C1[1, 1, 1, 1] - C1[1, 1, 2, 2]) / 2; rtol = 1.0e-3)

    lvl2 = ParticleAssembly(; boundary = PeriodicBox(1.0; cutoff = 1.5))
    add_matrix!(lvl2, Dict(:C => Homogenized(lvl1, ClusterModel())))
    add_particle!(lvl2, :q, (0.0, 0.0, 0.0), Ellipsoid(0.25), Dict(:C => _Cf()))
    C2 = components(homogenize(lvl2, ClusterModel(), :C))
    @test all(isfinite, C2)
    @test C2[1, 1, 1, 1] > C1[1, 1, 1, 1]        # a stiff particle stiffens it

    lvl3 = RVE()
    add_phase!(lvl3, :T, Ellipsoid(1.0), Dict(:C => Homogenized(lvl2, ClusterModel())); fraction = :rest)
    add_phase!(lvl3, :v, Ellipsoid(1.0), Dict(:C => TensISO{3}(1.0e-9, 1.0e-9)); fraction = 0.05)
    C3 = components(homogenize(lvl3, MoriTanaka(), :C))
    @test all(isfinite, C3)
    @test C3[1, 1, 1, 1] < C2[1, 1, 1, 1]        # adding porosity softens it
end

# A user cell with only the mandatory accessors: `cell_has_property` falls back
# on `cell_container_property`, an `ArgumentError` or a `KeyError` meaning
# "absent" and anything else being a bug that must surface.
struct _ProbeCell <: MeanFieldHomogenization.Core.AbstractHomogenizationCell
    props::Dict{Symbol, Dict{Symbol, Any}}
end
MeanFieldHomogenization.Core.cell_member_names(c::_ProbeCell) = collect(keys(c.props))
function MeanFieldHomogenization.Core.cell_container_property(c::_ProbeCell, name::Symbol, key::Symbol)
    key === :broken && error("a bug inside the cell")
    d = c.props[name]                                       # KeyError for an unknown member
    haskey(d, key) || throw(ArgumentError("member :$name has no :$key"))
    return d[key]
end

@testset "Multiscale — `cell_has_property` of a user cell" begin
    MC = MeanFieldHomogenization.Core
    cell = _ProbeCell(Dict(:a => Dict{Symbol, Any}(:C => _Cm())))
    @test MC.cell_has_property(cell, :a, :C)
    @test !MC.cell_has_property(cell, :a, :K)
    @test !MC.cell_has_property(cell, :zz, :C)
    @test !MC.has_nested_property(cell, :C)
    @test !MC.has_nested_property(cell, :K)
    # Swallowed by a bare `catch` before, which read the bug as "no property".
    @test_throws ErrorException MC.cell_has_property(cell, :a, :broken)
    @test_throws ErrorException MC.has_nested_property(cell, :broken)
end

@testset "Multiscale — introspection and the raw accessor" begin
    inner = cubic_lattice(:sc, Dict(:C => _Cm()), Dict(:C => _Ci()); fraction = 0.2, cutoff = 1.0)
    outer = RVE()
    add_phase!(outer, :M, Ellipsoid(1.0), Dict(:C => Homogenized(inner, ClusterModel())); fraction = :rest)
    add_phase!(outer, :F, Ellipsoid(1.0), Dict(:C => _Cf()); fraction = 0.2)
    @test MeanFieldHomogenization.Core.has_nested_property(outer, :C)
    # A member that lacks the property is skipped, not an error.
    @test !MeanFieldHomogenization.Core.has_nested_property(outer, :K)

    asm = ParticleAssembly(; boundary = PeriodicBox(1.0; cutoff = 1.0))
    add_matrix!(asm, Dict(:C => _Cm()))
    add_particle!(asm, :p, (0.0, 0.0, 0.0), Ellipsoid(0.2), Dict(:C => _Ci()))
    @test !MeanFieldHomogenization.Core.has_nested_property(asm, :C)

    MC = MeanFieldHomogenization.Core
    @test MC.cell_has_property(outer, :M, :C)
    @test !MC.cell_has_property(outer, :M, :K)
    @test !MC.cell_has_property(outer, :nope, :C)
    @test MC.cell_has_property(asm, :matrix, :C)
    @test !MC.cell_has_property(asm, :matrix, :K)
    @test MC.cell_has_property(asm, :p, :C)
    @test !MC.cell_has_property(asm, :p, :K)
    @test !MC.cell_has_property(asm, :nope, :C)
    lam = Laminate()
    add_layer!(lam, :A, Dict(:C => _Cm()); thickness = 1.0)
    @test MC.cell_has_property(lam, :A, :C)
    @test !MC.cell_has_property(lam, :A, :K)
    @test !MC.cell_has_property(lam, :nope, :C)

    # The raw accessor must NOT resolve — that is what type inspections rely on.
    @test MeanFieldHomogenization.Core.cell_container_property(outer, :M, :C) isa Homogenized
    @test phase_property(outer, :M, :C) isa TensND.AbstractTens  # the resolving one does

    # An assembly nested under an *iterative* outer scheme: the memoization of
    # `Homogenized` is what keeps the inner cell from being re-homogenized on
    # every iteration, so this has to stay finite and cheap.
    @test all(isfinite, components(homogenize(outer, SelfConsistent(; maxiters = 40), :C)))
end

@testset "Multiscale — nested sensitivity through the scales" begin
    inner = cubic_lattice(:sc, Dict(:C => _Cm()), Dict(:C => _Ci()); fraction = 0.3, cutoff = 2.0)
    outer = RVE()
    add_phase!(outer, :M, Ellipsoid(1.0), Dict(:C => Homogenized(inner, ClusterModel())); fraction = :rest)
    add_phase!(outer, :F, Ellipsoid(1.0), Dict(:C => _Cf()); fraction = 0.2)

    # A modulus of the assembly's own matrix, two scales down.
    lens = nested(:M, :C, property(:matrix, :C, :μ))
    x₀ = get_param(outer, lens)
    d_ad = derivative(outer, MoriTanaka(), lens; indexer = _idx)
    d_fd = (
        _idx(homogenize(set_param(outer, lens, x₀ + 1.0e-6), MoriTanaka(), :C)) -
            _idx(homogenize(set_param(outer, lens, x₀ - 1.0e-6), MoriTanaka(), :C))
    ) / 2.0e-6
    @test isfinite(d_ad)
    @test d_ad ≈ d_fd rtol = 1.0e-6
end

@testset "Multiscale — lenses that do not apply to an assembly" begin
    asm = cubic_lattice(:sc, Dict(:C => _Cm()), Dict(:C => _Ci()); fraction = 0.2)
    # An assembly stores no amount and no distribution shape; the message must
    # say so and name the lens that does the job.
    for lens in (amount(:p1), geometry(:p1, :semi_axes), shape_param(:semi_axes))
        e = try
            get_param(asm, lens)
            nothing
        catch err
            err
        end
        @test e isa ArgumentError
        @test occursin("ParticleAssembly", sprint(showerror, e))
    end
    # The ones that do apply.
    @test get_param(asm, radius_param(:p1)) == particle_geometry(asm, :p1).semi_axes[1]
    @test get_param(asm, center_param(:p1, 1)) == particle_center(asm, :p1)[1]
    # `property` addresses the *stored* TensND datum, so on a `TensISO{4}` the
    # `:μ` and `:k` are the moduli, `:β = 2μ` and `:α = 3k` the stored coefficients,
    # as for the `RVE` lens.
    @test get_param(asm, property(:p1, :C, :μ)) ≈ 6.0 rtol = 1.0e-12
    @test get_param(asm, property(:p1, :C, :β)) ≈ 12.0 rtol = 1.0e-12
    @test get_param(asm, property(:matrix, :C, :k)) ≈ 1.0 rtol = 1.0e-12
    @test get_param(asm, property(:matrix, :C, :α)) ≈ 3.0 rtol = 1.0e-12
end
