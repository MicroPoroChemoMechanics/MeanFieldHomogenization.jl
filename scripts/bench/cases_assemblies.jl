# =============================================================================
#  cases_assemblies.jl: particles at given positions.
#
#  The equivalent inclusion method, the cluster model and the multipole
#  expansion, in elasticity and in conduction, with the concentration tensors
#  of each particle.
# =============================================================================

let Cm = TensISO{3}(3 * 1.0, 2 * 0.4), Ci = TensISO{3}(3 * 10.0, 2 * 6.0), Cνμ = (μ, ν) -> TensISO{3}(2μ * (1 + ν) / (1 - 2ν), 2μ)
    pair = () -> begin
        asm = ParticleAssembly(; boundary = MixedBC(Ellipsoid(4.0)))
        add_matrix!(asm, Dict(:C => Cm))
        add_particle!(asm, :p1, (-1.5, 0.0, 0.0), Ellipsoid(1.0), Dict(:C => Ci))
        add_particle!(asm, :p2, (1.5, 0.0, 0.0), Ellipsoid(1.0), Dict(:C => Ci))
        asm
    end
    lattice = (prop, P₀, P₁) -> cubic_lattice(:sc, Dict(prop => P₀), Dict(prop => P₁); fraction = 0.25, cutoff = 1.5)
    three = () -> begin
        asm = ParticleAssembly(; boundary = MixedBC(3.0))
        add_matrix!(asm, Dict(:C => Cνμ(1.0, 0.3)))
        centers = ([0.0, 0.0, 0.0], [1.0, 0.2, -0.1], [-0.3, 1.2, 0.4])
        stiffnesses = (Cνμ(20.0, 0.2), TensISO{3}(0.0, 0.0), Cνμ(0.2, 0.4))
        for (i, (c, R, C)) in enumerate(zip(centers, (0.5, 0.4, 0.6), stiffnesses))
            add_particle!(asm, Symbol(:p, i), c, Ellipsoid(R), Dict(:C => C))
        end
        asm
    end
    periodic = () -> begin
        asm = ParticleAssembly(; boundary = PeriodicBox(1.0))
        add_matrix!(asm, Dict(:K => TensISO{3}(1.0)))
        add_particle!(asm, :a, [0.0, 0.0, 0.0], Ellipsoid(0.25), Dict(:K => TensISO{3}(12.0)))
        add_particle!(asm, :b, [0.4, 0.45, 0.5], Ellipsoid(0.2), Dict(:K => TensISO{3}(0.1)))
        asm
    end
    periodic_elastic = () -> begin
        asm = ParticleAssembly(; boundary = PeriodicBox(1.0))
        add_matrix!(asm, Dict(:C => Cνμ(1.0, 0.3)))
        add_particle!(asm, :a, [0.0, 0.0, 0.0], Ellipsoid(0.25), Dict(:C => Cνμ(12.0, 0.2)))
        add_particle!(asm, :b, [0.4, 0.45, 0.5], Ellipsoid(0.2), Dict(:C => Cνμ(0.1, 0.4)))
        asm
    end

    bcase("assemblies/eim.pair.C"; group = :assemblies, tags = [:eim], setup = pair, body = a -> homogenize(a, EquivalentInclusion(), :C))
    bcase(
        "assemblies/eim.pair.C.concentrations"; group = :assemblies, tags = [:eim, :concentration], setup = pair,
        body = a -> concentration_tensors(a, EquivalentInclusion(), :C), checksum = ct -> default_checksum(ct.effective),
    )
    bcase(
        "assemblies/eim.lattice.K"; group = :assemblies, tags = [:eim, :conduction, :periodic],
        setup = () -> lattice(:K, TensISO{3}(1.0), TensISO{3}(20.0)), body = a -> homogenize(a, EquivalentInclusion(), :K),
    )
    bcase(
        "assemblies/cluster.lattice.C"; group = :assemblies, tags = [:cluster, :periodic],
        setup = () -> lattice(:C, Cm, Ci), body = a -> homogenize(a, ClusterModel(), :C),
    )
    bcase(
        "assemblies/cluster.lattice.K"; group = :assemblies, tags = [:cluster, :conduction, :periodic],
        setup = () -> lattice(:K, TensISO{3}(1.0), TensISO{3}(20.0)), body = a -> homogenize(a, ClusterModel(), :K),
    )
    bcase(
        "assemblies/mem.three.C.nmax2"; group = :assemblies, tags = [:mem],
        setup = three, body = a -> homogenize(a, MultipoleExpansion(; nmax = 2), :C),
    )
    bcase(
        "assemblies/mem.periodic.K.nmax2"; group = :assemblies, tags = [:mem, :conduction, :periodic],
        setup = periodic, body = a -> homogenize(a, MultipoleExpansion(; nmax = 2), :K),
    )
    bcase(
        "assemblies/mem.periodic.C.nmax2"; group = :assemblies, tags = [:mem, :periodic],
        setup = periodic_elastic, body = a -> homogenize(a, MultipoleExpansion(; nmax = 2), :C),
    )
    bcase(
        "assemblies/mem.periodic.K.concentrations"; group = :assemblies, tags = [:mem, :conduction, :concentration], setup = periodic,
        body = a -> concentration_tensors(a, MultipoleExpansion(; nmax = 2), :K), checksum = ct -> default_checksum(ct.effective),
    )
end
