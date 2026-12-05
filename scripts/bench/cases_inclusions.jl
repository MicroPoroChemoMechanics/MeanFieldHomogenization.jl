# =============================================================================
#  cases_inclusions.jl: inclusions that are not a homogeneous ellipsoid.
#
#  Layered spheres, confocal spheroids and coated cylinders (a boundary value
#  problem per inclusion instead of a Hill tensor), the Gaussian approximation
#  of an inclusion of any shape, and the plane problems.
# =============================================================================

function two_phase(shape, prop, P_M, P_I; fraction = 0.3, kw...)
    rve = RVE(; kw...)
    add_phase!(rve, :M, get(kw, :distribution_shape, Ellipsoid(1.0)), Dict(prop => P_M); fraction = :rest)
    add_phase!(rve, :I, shape, Dict(prop => P_I); fraction)
    return rve
end

# ── Layered spheres ──────────────────────────────────────────────────────────
let C_M = TensISO{3}(3 * 20.0, 2 * 8.0), C_core = TensISO{3}(3 * 80.0, 2 * 35.0), C_shell = TensISO{3}(3 * 5.0, 2 * 2.0)
    three = () -> LayeredSphere((0.4, 0.7, 1.0), ntuple(k -> TensISO{3}(3 * (10.0 + 20k), 2 * (4.0 + 8k)), 3))
    bcase(
        "inclusions/layered_sphere.contribution.n3"; group = :inclusions, tags = [:layered, :sphere],
        setup = three, body = s -> property_contribution(s, C_core, C_M),
    )
    bcase(
        "inclusions/layered_sphere.mt.C"; group = :inclusions, tags = [:layered, :sphere, :scheme],
        setup = () -> two_phase(LayeredSphere((0.8, 1.0), (C_core, C_shell)), :C, C_M, C_core),
        body = rve -> homogenize(rve, MoriTanaka(), :C),
    )
    bcase(
        "inclusions/layered_sphere.sc.C"; group = :inclusions, tags = [:layered, :sphere, :scheme],
        setup = () -> two_phase(LayeredSphere((0.8, 1.0), (C_core, C_shell)), :C, C_M, C_core),
        body = rve -> homogenize(rve, SelfConsistent(), :C),
    )
    bcase(
        "inclusions/layered_sphere.mt.K"; group = :inclusions, tags = [:layered, :sphere, :scheme, :conduction],
        setup = () -> two_phase(LayeredSphere((1.0, 1.01), (TensISO{3}(0.0), TensISO{3}(50.0))), :K, TensISO{3}(1.0), TensISO{3}(1.0); fraction = 0.2),
        body = rve -> homogenize(rve, MoriTanaka(), :K),
    )
end

# ── Confocal layered spheroids ───────────────────────────────────────────────
let Ce = (κ, μ) -> TensISO{3}(3κ, 2μ), c = sqrt(1 - (1 / 1.5)^2), semi = (0.9, 1.0)
    bcase(
        "inclusions/layered_spheroid.mt.K"; group = :inclusions, tags = [:layered, :spheroid, :scheme, :conduction],
        setup = () -> two_phase(
            LayeredSpheroid((2.9, 3.0), (sqrt(2.9^2 - 8.0), 1.0), (TensISO{3}(15.0), TensISO{3}(25.0)); Nseries = 6),
            :K, TensISO{3}(2.0), TensISO{3}(20.0); fraction = 0.15
        ),
        body = rve -> homogenize(rve, MoriTanaka(), :K),
    )
    bcase(
        "inclusions/layered_spheroid.mt.C"; group = :inclusions, tags = [:layered, :spheroid, :scheme],
        setup = () -> two_phase(
            LayeredSpheroid(semi, map(x -> sqrt(x^2 - c^2), semi), (Ce(5.0, 3.0), Ce(0.5, 0.3)); Nseries = 6),
            :C, Ce(1.0, 0.6), Ce(5.0, 3.0); fraction = 0.15
        ),
        body = rve -> homogenize(rve, MoriTanaka(), :C),
    )
end

# ── Coated cylinders ─────────────────────────────────────────────────────────
let ti = (k, l, m, n, p) -> TensND.ti_from_constants(k + m, k - m, l, n, p, (0.0, 0.0, 1.0))
    Cf, Cc, CM = ti(30.0, 12.0, 9.0, 150.0, 14.0), ti(4.0, 2.0, 1.5, 7.0, 1.5), TensISO{3}(3 * 6.0, 2 * 2.5)
    fiber = () -> MeanFieldHomogenization.Elasticity.Cylinder(1.0, 1.0, [0.0 1.0 0.0; 0.0 0.0 1.0; 1.0 0.0 0.0])
    bcase(
        "inclusions/layered_cylinder.contribution"; group = :inclusions, tags = [:layered, :cylinder],
        setup = () -> LayeredCylinder((0.8, 1.0), (Cf, Cc)), body = s -> property_contribution(s, Cf, CM),
    )
    bcase(
        "inclusions/layered_cylinder.mt.C"; group = :inclusions, tags = [:layered, :cylinder, :scheme],
        setup = () -> two_phase(LayeredCylinder((0.8, 1.0), (Cf, Cc)), :C, CM, Cf; distribution_shape = fiber()),
        body = rve -> homogenize(rve, MoriTanaka(), :C),
    )
end

# ── Gaussian approximation ───────────────────────────────────────────────────
# The solution is kept by the inclusion: it is built in the measured call.
let gaussian_A = (k₁, k₀) -> gradient_gradient_concentration(GaussianInclusion(Ellipsoid(1.0, 1.0, 0.6); n = 10), TensISO{3}(k₁), TensISO{3}(k₀))
    bcase(
        "inclusions/gaussian.conduction.n10"; group = :inclusions, tags = [:gaussian, :conduction],
        setup = () -> (20.0, 2.0), body = k -> gaussian_A(k...),
    )
    bcase(
        "inclusions/gaussian.conduction.n10.dual"; group = :inclusions, tags = [:gaussian, :conduction, :sens],
        setup = () -> [20.0, 2.0], body = k -> FD.gradient(v -> TensND.components(gaussian_A(v[1], v[2]))[1, 1], k),
    )
    bcase(
        "inclusions/gaussian.elastic.n10"; group = :inclusions, tags = [:gaussian],
        setup = () -> (MeanFieldHomogenization.iso_stiffness_E_nu(100.0, 0.2), MeanFieldHomogenization.iso_stiffness_E_nu(10.0, 0.3)),
        body = C -> gradient_gradient_concentration(GaussianInclusion(Ellipsoid(1.0); n = 10), C[1], C[2]),
    )
end

# ── The plane ────────────────────────────────────────────────────────────────
let c₀ = () -> plane_strain_stiffness(iso_stiffness_young_poisson(70.0, 0.25)), c₁ = () -> plane_strain_stiffness(iso_stiffness_young_poisson(200.0, 0.3))
    bcase(
        "inclusions/plane.hill.iso"; group = :inclusions, tags = [:plane, :hill],
        setup = () -> (Ellipsoid(1.0, 0.5), TensISO{2}(3 * 5.0, 2 * 2.0)), body = ctx -> hill_tensor(ctx...),
    )
    bcase(
        "inclusions/plane.hill.aniso"; group = :inclusions, tags = [:plane, :hill],
        setup = () -> (Ellipsoid(1.0, 0.5), TensND.Tens(Array(TensISO{2}(3 * 5.0, 2 * 2.0)))), body = ctx -> hill_tensor(ctx...),
    )
    plane_cell = (prop, P₀, P₁) -> begin
        disk = Ellipsoid(1.0; dim = 2)
        rve = RVE()
        add_phase!(rve, :M, disk, Dict(prop => P₀); fraction = :rest)
        add_phase!(rve, :I, disk, Dict(prop => P₁); fraction = 0.2)
        rve
    end
    bcase(
        "inclusions/plane.mt.C"; group = :inclusions, tags = [:plane, :scheme],
        setup = () -> plane_cell(:C, c₀(), c₁()), body = rve -> homogenize(rve, MoriTanaka(), :C),
    )
    bcase(
        "inclusions/plane.sc.C"; group = :inclusions, tags = [:plane, :scheme],
        setup = () -> plane_cell(:C, c₀(), c₁()), body = rve -> homogenize(rve, SelfConsistent(), :C),
    )
    bcase(
        "inclusions/plane.mt.K"; group = :inclusions, tags = [:plane, :scheme, :conduction],
        setup = () -> plane_cell(:K, TensISO{2}(1.0), TensISO{2}(5.0)), body = rve -> homogenize(rve, MoriTanaka(), :K),
    )
end
