# =============================================================================
#  cases_laws.jl: what a structural computation calls at each point.
#
#  One step of a homogenized nonlinear law, of a polycrystal, of a microcracked
#  material and of a fractured poroelastic rock; the laminates; the
#  concentration tensors of a cell.
# =============================================================================

const E_POINT = SVector(1.5e-3, -0.5e-3, -0.8e-3, 2.0e-4, -1.0e-4, 3.0e-4)
# The fluxes and the tangents of a response; its state is left out.
response_checksum(r) = default_checksum((values(r.fluxes), values(r.tangents)))
strain33(e) = from_tensors(TensND.Tensors.SymmetricTensor{2, 3}((i, j) -> (i == j == 3) ? e : 0.0))

bcase(
    "laws/homogenized.step"; group = :laws, tags = [:material_law],
    setup = () -> begin
        rve = RVE()
        add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(3 * 50.0e3, 2 * 1.0e4)); fraction = :rest)
        add_phase!(rve, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(3 * 100.0e3, 2 * 4.0e4)); fraction = 0.3)
        power = (m, σ₀) -> PowerLawElasticity(; k = 50.0e3, σ₀, ε₀ = 1.0e-3, m)
        h = NonlinearHomogenized(rve, Dict(:M => power(0.2, 100.0), :I => power(0.5, 300.0)))
        (h, initial_state(h))
    end,
    body = ctx -> point_update(ctx[1], E_POINT, ctx[2], 0.0), checksum = r -> default_checksum((r[1], r[2])),
)
bcase(
    "laws/polycrystal.step"; group = :laws, tags = [:material_law, :polycrystal],
    setup = () -> begin
        rng = MersenneTwister(5)
        grain = frame -> CrystalViscoplasticity(; C₁₁ = 168.4e3, C₁₂ = 121.4e3, C₄₄ = 75.4e3, K = 0.2, n = 10, τ₀ = 10.0, frame)
        pc = Polycrystal(grain.([random_basis(rng) for _ in 1:5]))
        (pc, initial_state(pc))
    end,
    body = ctx -> material_response(ctx[1], (ε = TensND.from_mandel(SVector(1.0e-5, 0.0, 0.0, 0.0, 0.0, 0.0)),), ctx[2], 1.0), checksum = response_checksum,
)

let C0 = TensISO{3}(3 * 30.0, 2 * 18.0), KS = 1.0e-18
    bcase(
        "laws/microcracked.step"; group = :laws, tags = [:constitutive, :cracks],
        setup = () -> begin
            rve = RVE()
            add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C0); fraction = :rest)
            add_phase!(rve, :F1, PennyCrack(1.0; euler_angles = (0.0, 0.0)), Dict(:C => C0); density = 0.1)
            mat = MicrocrackedMaterial(rve, MoriTanaka(); ω₀ = (1.0e-3,))
            (mat, initial_state(mat))
        end,
        body = ctx -> material_response(ctx[1], strain33(-1.0e-8), ctx[2], 0.0), checksum = response_checksum,
    )
    bcase(
        "laws/poroelastic.step"; group = :laws, tags = [:constitutive, :cracks, :poro],
        setup = () -> begin
            props = Dict(:C => C0, :K => TensISO{3}(KS))
            rve = RVE()
            add_phase!(rve, :M, Ellipsoid(1.0), props; fraction = :rest)
            add_phase!(rve, :F, ConductiveCrack(1.0; conductivity = 4.0e-18), props; density = 0.1)
            mat = FracturedPoroelasticRock(rve, MoriTanaka(); ω₀ = (1.0e-3,), k_matrix = KS)
            (mat, initial_state(mat))
        end,
        # A cache per call: the first evaluation at a point, not its replay.
        body = ctx -> material_response(ctx[1], (; ε = strain33(-1.0e-5), p = 0.0), ctx[2], 0.0; cache = MaterialCache()),
        checksum = response_checksum,
    )
end

# ── Laminates ────────────────────────────────────────────────────────────────
let km = (k, μ) -> SMatrix{6, 6}(mandel(TensISO{3}(3k, 2μ))), Z = zero(SMatrix{6, 6, Float64}), Z3 = zero(SMatrix{3, 3, Float64})
    bcase(
        "laws/laminate.stiffness.kernel"; group = :laws, tags = [:laminate],
        setup = () -> ((km(2.0, 0.8), km(0.5, 0.2)), (0.3, 0.7)), body = ctx -> MFHC.laminate_stiffness(ctx[1], ctx[2], Z, Z),
    )
    bcase(
        "laws/laminate.conductivity.kernel"; group = :laws, tags = [:laminate, :conduction],
        setup = () -> (ntuple(i -> SMatrix{3, 3}(Diagonal(fill((2.0, 0.3, 1.0)[i], 3))), 3), (0.2, 0.45, 0.35)),
        body = ctx -> MFHC.laminate_conductivity(ctx[1], ctx[2], Z3, Z3),
    )
    bcase(
        "laws/laminate.homogenize"; group = :laws, tags = [:laminate],
        setup = () -> begin
            lam = Laminate(; normal = (0, 0, 1))
            add_layer!(lam, :A, Dict(:C => TensISO{3}(3.0, 0.8)); thickness = 0.3)
            add_layer!(lam, :B, Dict(:C => TensISO{3}(30.0, 12.0)); thickness = 0.7)
            lam
        end,
        body = lam -> homogenize(lam, Laminated(), :C),
    )
end

# ── Concentration tensors of a cell ──────────────────────────────────────────
for (name, scheme) in (("mt", () -> MoriTanaka(:M)), ("sc", () -> SelfConsistent()), ("differential", () -> DifferentialScheme(:M)))
    bcase(
        "laws/concentrations.$name"; group = :laws, tags = [:concentration, :scheme],
        setup = () -> begin
            rve = RVE(; distribution_shape = Ellipsoid(1.0))
            add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(30.0, 10.0)); fraction = :rest)
            add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 0.4), Dict(:C => TensISO{3}(90.0, 40.0)); fraction = 0.2)
            rve
        end,
        body = rve -> concentration_tensors(rve, scheme(), :C),
        checksum = ct -> default_checksum((ct.effective, gradient_gradient_concentration(ct, :I))),
    )
end
