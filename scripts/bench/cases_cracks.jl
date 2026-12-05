# =============================================================================
#  cases_cracks.jl: cracks beyond the elliptic one.
#
#  Stress intensity factors and crack opening tensors by Rice's integration
#  (annular, arc and point-grown cracks), plane cracks of any contour by the
#  Gaussian approximation, cracks of the plane, conductive cracks and the
#  fracture quantities read from a cell.
# =============================================================================

let C = MeanFieldHomogenization.iso_stiffness_E_nu(10.0, 0.3), K = TensISO{3}(2.0)
    arc = () -> CircularArcCrack(1.3, 1.0; euler_angles = (0.2, 0.9, -0.4))
    bcase("cracks/arc.rice.C"; group = :cracks, tags = [:rice, :arc], setup = arc, body = a -> inverse_property_contribution(a, C; method = :rice))
    bcase("cracks/arc.rice.K"; group = :cracks, tags = [:rice, :arc, :conduction], setup = arc, body = a -> inverse_property_contribution(a, K; method = :rice))
    bcase("cracks/arc.closed_form.C"; group = :cracks, tags = [:arc], setup = arc, body = a -> inverse_property_contribution(a, C))
    bcase(
        "cracks/arc.sif"; group = :cracks, tags = [:arc, :sif],
        setup = () -> (a = CircularArcCrack(1.0, 1.0e-4); (a, TensND.Tens(SMatrix{3, 3}(0.2, 0.5, 1.0, 0.5, -0.3, 0.7, 1.0, 0.7, 2.0), crack_basis(a)))),
        body = ctx -> sif(ctx[1], C, ctx[2]; tip = 1),
    )
    bcase("cracks/annular.rice"; group = :cracks, tags = [:rice, :annular], setup = () -> AnnularCrack(1.0, 0.5), body = a -> cod_tensor(a, C))
    bcase("cracks/annular.opening"; group = :cracks, tags = [:annular], setup = () -> AnnularCrack(1.0, 0.5), body = a -> cod_tensor(a, C; method = :opening))
    bcase(
        "cracks/rice.point_grown"; group = :cracks, tags = [:rice],
        setup = () -> RiceCrack(
            1.0; K_I = (ρ, ν) -> 2sqrt(ρ / π), K_II = (ρ, ν) -> 4sqrt(ρ / π) / (2 - ν),
            K_III = (ρ, ν) -> 4 * (1 - ν) * sqrt(ρ / π) / (2 - ν)
        ),
        body = a -> cod_tensor(a, C),
    )
    bcase(
        "cracks/elliptic.sif"; group = :cracks, tags = [:sif],
        setup = () -> begin
            crack = EllipticCrack(2.0, 0.6)
            l̂, m̂, n̂ = (TensND.tens_basis(crack_basis(crack), i) for i in 1:3)
            (crack, n̂ ⊗ n̂, cos(0.7) * l̂ + sin(0.7) * m̂)
        end,
        body = ctx -> sif(ctx[1], C, ctx[2]; y₀ = ctx[3]),
    )

    # Plane cracks of any contour: the solution is kept by the crack, which is
    # therefore built in the measured call.
    bcase("cracks/planar.disk.cod.n32"; group = :cracks, tags = [:gaussian, :planar], setup = () -> 32, body = n -> cod_tensor(PlanarCrack(Disk(1.0); n), C))
    bcase(
        "cracks/planar.ellipse.sif.n32"; group = :cracks, tags = [:gaussian, :planar, :sif],
        setup = () -> begin
            l̂, m̂, n̂ = (TensND.tens_basis(crack_basis(EllipticCrack(1.0, 0.5)), i) for i in 1:3)
            n̂ ⊗ n̂ + 0.3 * (l̂ ⊗ n̂ + n̂ ⊗ l̂) + 0.2 * (m̂ ⊗ n̂ + n̂ ⊗ m̂)
        end,
        body = Σ -> sif(PlanarCrack(Ellipse(1.0, 0.5); n = 32, size = 1.0), C, Σ; point = (cos(0.8), 0.5sin(0.8)), normal = (cos(0.8), 2sin(0.8))),
    )
end

# ── Cracks of the plane ──────────────────────────────────────────────────────
let C₂ = TensISO{2}(2.0, 1.0), Σ = () -> Tens([0.3 0.4; 0.4 1.1])
    bcase("cracks/plane.ribbon.sif"; group = :cracks, tags = [:plane, :sif], setup = () -> (RibbonCrack(0.7; angle = 0.6), Σ()), body = ctx -> sif(ctx[1], C₂, ctx[2]))
    bcase(
        "cracks/plane.interacting.sif"; group = :cracks, tags = [:plane, :sif, :interaction],
        setup = () -> ([[-0.55, 0.0] => RibbonCrack(0.45; angle = 0.0), [0.55, 0.0] => RibbonCrack(0.45; angle = 0.0)], Tens([0.0 0.0; 0.0 1.0])),
        body = ctx -> sif(ctx[1], C₂, ctx[2]),
    )
end

# ── Conductive cracks and fracture quantities ────────────────────────────────
let C_s = iso_stiffness(20.0, 12.0)
    bcase(
        "cracks/conductive.contribution"; group = :cracks, tags = [:conduction],
        setup = () -> ConductiveCrack(1.0; conductivity = 2.0e-2), body = c -> property_contribution(c, TensISO{3}(1.0e-3)),
    )
    bcase(
        "cracks/fracture_permeability.two_families"; group = :cracks, tags = [:conduction, :scheme],
        setup = () -> (
            ConductiveCrack(1.0; conductivity = 1.0e-3, euler_angles = (π / 2, 0.0)),
            ConductiveCrack(1.0; conductivity = 1.0e-3, euler_angles = (π / 2, π / 2)),
        ),
        body = fams -> fracture_permeability(1.0e-6, fams, (0.05, 0.05)),
    )
    bcase(
        "cracks/fracture_compliance.mt"; group = :cracks, tags = [:seismic],
        setup = () -> begin
            rve = RVE()
            add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
            add_phase!(rve, :F, PennyCrack(1.0; euler_angles = (0.4, 0.9, 0.0)), Dict(:C => 0 * C_s); density = 0.05)
            rve
        end,
        body = rve -> fracture_compliance(rve, MoriTanaka(:M), :F), checksum = r -> default_checksum((r.Z_N, r.Z_T, r.Z)),
    )
    bcase(
        "cracks/fractured_stiffness.two_sets"; group = :cracks, tags = [:seismic],
        setup = () -> ([0.0, 0.0, 1.0], normalize([1.0, 1.0, 0.5])),
        body = n -> fractured_stiffness(C_s, n[1] => (0.01, 0.02), n[2] => (0.005, 0.008)),
    )
    bcase(
        "cracks/density_tensors.three_families"; group = :cracks, tags = [:seismic],
        setup = () -> [
            (0.06, PennyCrack(1.0; euler_angles = (0.0, 0.0))), (0.05, PennyCrack(1.0; euler_angles = (π / 4, 0.0))),
            (0.04, PennyCrack(1.0; euler_angles = (π / 3, π / 5))),
        ],
        body = fam -> dilute_crack_compliance(crack_density_tensors(fam)..., TensISO{3}(3 * 30.0, 2 * 18.0)),
    )
    bcase(
        "cracks/differential.three_families"; group = :cracks, tags = [:scheme, :differential],
        setup = () -> begin
            CS = TensISO{3}(3 * 30.0, 2 * 18.0)
            rve = RVE()
            add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => CS); fraction = :rest)
            for (name, angles, ε) in ((:F1, (0.0, 0.0), 0.06), (:F2, (π / 4, 0.0), 0.05), (:F3, (π / 4, π), 0.04))
                add_phase!(rve, name, PennyCrack(1.0; euler_angles = angles), Dict(:C => CS); density = ε)
            end
            rve
        end,
        body = rve -> homogenize(rve, DifferentialScheme(:M; abstol = 1.0e-12, reltol = 1.0e-12)),
    )
end
