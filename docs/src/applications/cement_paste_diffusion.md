# [Cement paste: chloride diffusivity and elasticity](@id app-cement-paste-diffusion)

!!! info "Before this page"
    [Multiscale elasticity of a hydrating cement paste](@ref app-cement-paste),
    whose Powers fractions and composite sphere are taken up again here,
    [Extension to conductivity](@ref th-conductivity), where the second-order
    problem solved for the diffusivity `:D` is set out, and
    [Multiscale models](@ref man-multiscale) for the declarative form of the
    two-scale chain.

Following [achourCBM2020](@citet) — and mirroring the corresponding chapter of
the Echoes book [echoes](@cite) — this page builds a multi-scale micromechanical
model of Portland cement paste that **simultaneously predicts its elastic moduli
and its chloride diffusivity** from a single microstructural description, as a
function of the water-to-cement ratio ``w/c`` and the hydration degree
``\alpha``.

Two models of increasing complexity are presented:

- an **engineering model** (two scales): hydrate foam + clinker;
- a **detailed model** (three scales): C-S-H gel → hydrate layers → cement paste.

The self-consistent scheme is used at each scale to capture the **percolation**
of both the solid skeleton (governing stiffness) and the pore network (governing
diffusivity). The detailed model assembles a genuine composite sphere — an
anhydrous core coated by inner- and outer-hydrate shells — which enters the
scheme through its concentration tensors, exactly as in Echoes [echoes](@cite).

Because a single [`RVE`](@ref) carries several property keys at once, the *same*
microstructure is homogenized for stiffness (`:C`, a 4th-order tensor) and for
diffusivity (`:D`, a 2nd-order tensor). All diffusivities are normalized by the
bulk-water value ``D_{\mathrm{bulk}} = 1``. The moduli are **undrained**, since
the measured moduli the model is compared with are dynamic moduli of saturated
pastes: here the pores are filled with water treated as an elastic phase of
bulk modulus ``k_w = 2.3`` GPa and zero shear modulus. This approximates the
Biot–Gassmann undrained moduli the paper applies at each scale (its Eqs. (19)
and (20)), which keep the drained shear modulus; with it the modulus of the
Helmuth and Turk paste below is recovered to 0.3 %. The parameters are read
from the package's literature file.

```@example diffusion
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using Plots, JSON
gr();

paper = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "achourCBM2020.json"))
q(name) = paper["quantities"][name]["value"]

# Isotropic property helpers.
Diso(d) = TensISO{3}(d)             # isotropic 2nd-order diffusivity d·𝟏
avg_D(D) = tr(Array(D)) / 3         # scalar diffusivity from a 2nd-order tensor
const D_bulk = Diso(1.0)            # capillary / bulk-water diffusivity
const C_water = iso_stiffness(q("k_water"), 0.0)   # water in the pores: undrained moduli
const Z2 = Diso(0.0)                # zero diffusivity (impervious solid)
nothing # hide
```

```@example diffusion
Main.show_literature("achourCBM2020") # hide
```

## Volume fractions: Powers' hydration model

The volume fractions of the main phases follow Powers' hydration model as
functions of ``w/c`` and ``\alpha`` [achourCBM2020](@cite):

```math
f_a = \frac{1-\alpha}{1+\rho_a\,w/c}, \quad
f_h = \frac{\kappa_h\,\alpha}{1+\rho_a\,w/c}, \quad
f_{\mathrm{cp}} = 1 - f_a - f_h,
```

with ``\rho_a = 3.13`` (clinker-to-water density ratio) and ``\kappa_h = 2.13``
(hydrate volume per unit volume of clinker). Hydration stops when the pore space
is filled:

```math
\alpha_{\max} = \min\!\left(1,\; \frac{\rho_a\,w/c}{\kappa_h-1}\right).
```

The Tennis–Jennings correlation [tennis2000](@cite) gives the mass ratio of
low-density (LD) to total C-S-H, which splits the hydration products into an
**inner layer** (HD-C-S-H, porosity ``\varphi_{\mathrm{HD}} = 0.24``) and an **outer
layer** (LD-C-S-H, ``\varphi_{\mathrm{LD}} = 0.37``), with a fraction ``\eta = 20\%`` of
crystalline hydrates (portlandite) in each.

```@example diffusion
const ρ_a, κ_h, η = q("rho_a"), q("kappa_h"), q("eta")
const φ_HD, φ_LD = q("phi_hdcsh"), q("phi_ldcsh")
const φ_od0 = q("phi_od_init")   # initial small-capillary fraction in the outer domain

αmax(wc) = min(1.0, wc * ρ_a / (κ_h - 1.0))

fa(wc, α) = (1.0 - α) / (1.0 + ρ_a * wc)
fh(wc, α) = κ_h * α / (1.0 + ρ_a * wc)
fcp(wc, α) = max(0.0, 1.0 - fa(wc, α) - fh(wc, α))

mLD(wc, α) = min(1.0, q("Mr_a0") + α * (q("Mr_a_wc") * wc + q("Mr_a_1")))
function μLD(wc, α)
    mr = mLD(wc, α)
    return mr * (1.0 - φ_HD) / (1.0 - φ_LD + mr * (φ_LD - φ_HD))
end

fihp(wc, α) = (1.0 - μLD(wc, α)) * fh(wc, α)   # inner hydration products
fohp(wc, α) = μLD(wc, α) * fh(wc, α)           # outer hydration products

function ψf(wc, α)
    denom = 1.0 - fa(wc, α) - fihp(wc, α)
    return denom < 1.0e-12 ? 0.0 : fohp(wc, α) / denom
end
function fscp(wc, α)                            # small capillary pores
    φ = φ_od0 * (1.0 - ψf(wc, α))
    return fohp(wc, α) * φ / max(1.0 - φ, 1.0e-12)
end
flcp(wc, α) = max(0.0, fcp(wc, α) - fscp(wc, α))  # large capillary pores

(fa = round(fa(0.4, 0.8), digits = 4), fcp = round(fcp(0.4, 0.8), digits = 4))
```

## Engineering model

The engineering model [pichler2011, achourCBM2020](@cite) involves two
homogenization steps:

1. **Level I — hydrate foam** (self-consistent): an aging disordered assemblage
   of hydration products and capillary pores. The hydrates are oblate spheroids
   (``\omega_h = 0.013``) so that the solid percolates at the observed setting
   degree; the capillary pores are prolate (``\omega_{\mathrm{cp}} = 6``) so the pore
   network stays connected throughout hydration.
2. **Level II — cement paste** (Mori–Tanaka): spherical anhydrous clinker
   inclusions embedded in the hydrate-foam matrix.

The same phase properties serve the mechanical and the diffusion problems.

```@example diffusion
const C_anhyd = iso_stiffness_E_nu(q("E_clinker"), q("nu_clinker"))          # anhydrous clinker
const C_hyd = iso_stiffness_E_nu(q("E_hydrates_eng"), q("nu_hydrates_eng"))  # hydration products (calibrated)
const D_hyd = Diso(q("D_hydrates_eng"))       # hydrate diffusivity, fitted on Yu and Page (1991)

const ω_h, ω_cp = q("omega_h"), q("omega_cp")

function engineering_model(wc, α = -1.0)
    α < 0 && (α = αmax(wc))
    _fa, _fh, _fcp = fa(wc, α), fh(wc, α), fcp(wc, α)
    ft = _fh + _fcp                       # foam total (= 1 - fa)
    ft < 1.0e-10 && return (nothing, nothing)

    # Level I — hydrate foam (SC): HYD taken as the reference matrix.
    foam = RVE()
    add_phase!(foam, :HYD, Ellipsoid(1.0, 1.0, ω_h), Dict(:C => C_hyd, :D => D_hyd); fraction = :rest, symmetrize = IsoSymmetrize())
    add_phase!(
        foam, :CAP, Ellipsoid(1.0, 1.0, ω_cp), Dict(:C => C_water, :D => D_bulk);
        fraction = _fcp / ft, symmetrize = IsoSymmetrize()
    )
    C_foam = homogenize(foam, SelfConsistent(), :C)
    D_foam = homogenize(foam, SelfConsistent(), :D)

    # Level II — cement paste (MT): clinker spheres in the foam matrix.  The
    # diffusion step stays meaningful even before the solid skeleton percolates
    # (the impervious clinker still dilutes the foam diffusivity), so it is
    # computed unconditionally; only the stiffness is gated on percolation — as
    # in the Echoes reference, whose `C_foam.k` returns NaN below the threshold
    # and thus falls through to the same clinker-diluted diffusion.
    paste = RVE()
    add_phase!(paste, :FOAM, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_foam, :D => D_foam); fraction = :rest)
    add_phase!(
        paste, :CLINKER, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_anhyd, :D => Z2);
        fraction = _fa
    )
    D_cp = homogenize(paste, MoriTanaka(), :D)
    k_mu(C_foam)[2] < 1.0e-6 && return (0.0, avg_D(D_cp))  # foam not percolated ⇒ E=0

    C_cp = homogenize(paste, MoriTanaka(), :C)
    return (E_nu(C_cp)[1], avg_D(D_cp))
end

engineering_model(0.4, 0.6)
```

### One microstructure, two physics

The two-scale chain above homogenizes the *same* foam twice — once for `:C`
and once for `:D` — and then hands both results to the paste. Written
[declaratively](@ref man-multiscale), the foam is described once and the same
nested object answers both keys, because a `Homogenized` with no explicit
`property` **inherits the key it is stored under**:

```@example diffusion
function engineering_declarative(wc, α = -1.0)
    α < 0 && (α = αmax(wc))
    _fa, _fh, _fcp = fa(wc, α), fh(wc, α), fcp(wc, α)
    ft = _fh + _fcp

    foam = RVE()
    add_phase!(foam, :HYD, Ellipsoid(1.0, 1.0, ω_h), Dict(:C => C_hyd, :D => D_hyd); fraction = :rest, symmetrize = IsoSymmetrize())
    add_phase!(foam, :CAP, Ellipsoid(1.0, 1.0, ω_cp), Dict(:C => C_water, :D => D_bulk);
        fraction = _fcp / ft, symmetrize = IsoSymmetrize())

    h = Homogenized(foam, SelfConsistent())          # answers :C AND :D
    paste = RVE()
    add_phase!(paste, :FOAM, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => h, :D => h); fraction = :rest)
    add_phase!(paste, :CLINKER, Ellipsoid(1.0, 1.0, 1.0),
        Dict(:C => C_anhyd, :D => Z2); fraction = _fa)
    return paste
end

let wc = 0.4, α = 0.6
    paste = engineering_declarative(wc, α)
    E_d = E_nu(homogenize(paste, MoriTanaka(), :C))[1]
    D_d = avg_D(homogenize(paste, MoriTanaka(), :D))
    E_x, D_x = engineering_model(wc, α)
    (ΔE = abs(E_d - E_x), ΔD = abs(D_d - D_x))
end
```

The two agree exactly. Note what the declarative form does *not* change: the
percolation condition (`k_mu(C_foam)[2] < 1e-6 ⇒ E = 0`) is a decision taken
*between* the scales, so it stays in the explicit driver — which is why the
production model on this page keeps the explicit form. The declarative
variant is shown here for the microstructure-description saving, which is
what it is good at.

The effective Young modulus and (log-scale) chloride diffusivity over the
whole hydration range, for a set of water-to-cement ratios:

```@example diffusion
const WC_LIST = (0.30, 0.40, 0.50, 0.60)

function model_curves(model, wc; n = 60)
    # Linear α grid, as in the Echoes reference (from α = 0.02 to α_max).
    αs = range(0.02, αmax(wc); length = n)
    E = Float64[]
    D = Float64[]
    a = Float64[]
    for α in αs
        e, d = model(wc, α)
        (e === nothing || d === nothing) && continue
        push!(a, α); push!(E, e); push!(D, d)
    end
    return a, E, D
end

function plot_model(model, title)
    pE = plot(; xlabel = "α", ylabel = "E_hom (GPa)", title = "$title — modulus",
        legend = :topleft, framestyle = :box)
    pD = plot(; xlabel = "α", ylabel = "D_hom / D_bulk", yscale = :log10,
        title = "$title — diffusivity", legend = :topright, framestyle = :box)
    for wc in WC_LIST
        a, E, D = model_curves(model, wc)
        plot!(pE, a, E; label = "w/c=$wc", lw = 2)
        plot!(pD, a, max.(D, 1.0e-8); label = "w/c=$wc", lw = 2)
    end
    return plot(pE, pD; layout = (1, 2), left_margin = 8Plots.mm, bottom_margin = 8Plots.mm, size = (1000, 450))
end

plot_model(engineering_model, "Engineering model")
```

## Detailed model

The detailed three-scale model tracks the C-S-H gel microstructure at the
nanometer scale, the inner/outer hydrate layers at the micrometer scale, and the
cement-paste assembly at the grain scale.

### Level 0 — C-S-H gels

Both HD- and LD-C-S-H gels are self-consistent assemblages of **oblate solid
bricks** (``\omega_s = 0.12``, ``E = 63`` GPa, ``\nu = 0.27``, impervious) and
**prolate gel pores** (``\omega_p = 1/\omega_s \approx 8.3``,
``D_{\mathrm{gel}} = 0.0246\,D_{\mathrm{bulk}}``). The prolate pore shape is what keeps the
gel diffusivity non-zero at the HD porosity ``\varphi_{\mathrm{HD}} = 0.24``. The gel
properties are fixed (independent of ``w/c`` and ``\alpha``), so they are
computed once.

```@example diffusion
const ω_s = q("omega_s_csh")
const ω_p = 1.0 / ω_s
const C_brick = iso_stiffness_E_nu(q("E_csh_brick"), q("nu_csh_brick"))
const C_crystal = iso_stiffness_E_nu(q("E_portlandite"), q("nu_portlandite"))   # portlandite
const D_gel = Diso(q("D_gel_pores"))

function homogenize_csh(φ)
    gel = RVE()
    add_phase!(gel, :BRICK, Ellipsoid(1.0, 1.0, ω_s), Dict(:C => C_brick, :D => Z2); fraction = :rest, symmetrize = IsoSymmetrize())
    add_phase!(
        gel, :PORE, Ellipsoid(1.0, 1.0, ω_p), Dict(:C => C_water, :D => D_gel);
        fraction = φ, symmetrize = IsoSymmetrize()
    )
    C = homogenize(gel, SelfConsistent(), :C)
    D = homogenize(gel, SelfConsistent(), :D)
    return C, D
end

C_HD, D_HD = homogenize_csh(φ_HD)
C_LD, D_LD = homogenize_csh(φ_LD)
(E_HD = round(E_nu(C_HD)[1], digits = 2), D_HD = round(avg_D(D_HD), sigdigits = 3), D_HD_paper = q("D_hdcsh"),
    E_LD = round(E_nu(C_LD)[1], digits = 2), D_LD = round(avg_D(D_LD), sigdigits = 3), D_LD_paper = q("D_ldcsh"))
```

### Level I — inner and outer hydrate layers

The **inner layer** is a self-consistent mixture of HD-C-S-H gel and spherical
nano-crystals. The **outer layer** is a self-consistent mixture of oblate
LD-C-S-H particles (``\omega_{\mathrm{LD}} = 0.138``, the aspect ratio calibrated
on early-age moduli, rounded to 0.14 in Table 1 of the paper) and spherical
small capillary pores. The micro-crystals, much larger than these pores, enter
only at the next level.

```@example diffusion
const ω_LD = q("omega_ldcsh")

function inner_layer_props()
    r = RVE()
    add_phase!(r, :CSH, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_HD, :D => D_HD); fraction = :rest)
    add_phase!(
        r, :CRYSTAL, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_crystal, :D => Z2);
        fraction = η
    )
    return homogenize(r, SelfConsistent(), :C), homogenize(r, SelfConsistent(), :D)
end

const C_inner, D_inner = inner_layer_props()   # fixed, α-independent

function outer_layer_props(wc, α)
    f_ld, _fscp = (1.0 - η) * fohp(wc, α), fscp(wc, α)   # LD-C-S-H and small capillary pores
    f_tot = f_ld + _fscp
    f_tot < 1.0e-12 && return C_LD, D_LD
    r = RVE()
    add_phase!(r, :LDCSH, Ellipsoid(1.0, 1.0, ω_LD), Dict(:C => C_LD, :D => D_LD); fraction = :rest, symmetrize = IsoSymmetrize())
    add_phase!(
        r, :SCP, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_water, :D => D_bulk);
        fraction = _fscp / f_tot
    )
    return homogenize(r, SelfConsistent(), :C), homogenize(r, SelfConsistent(), :D)
end
nothing # hide
```

### Level II — cement paste

The paste is a generalized self-consistent scheme with three inclusion types: a
three-layer composite sphere (anhydrous core + inner layer + outer layer),
spherical **large capillary pores** and spherical **micro-crystals**. The layer radii are recovered from the
cumulative layer volume fractions; because a [`LayeredSphere`](@ref) stores one
property family, the stiffness and diffusivity problems each get their own sphere
(same radii, different per-layer moduli).

```@example diffusion
# Ascending radii from layer volume fractions g₁,…,g_M (outer radius = 1).
function layer_radii(gs)
    c = cumsum(collect(gs))
    total = c[end]
    return ntuple(k -> (c[k] / total)^(1 / 3), length(gs))
end

# Coerce a homogenized isotropic result to a TensISO the sphere can store.
iso_C(C) = (k = k_mu(C); iso_stiffness(k[1], k[2]))
iso_D(D) = Diso(avg_D(D))

function detailed_model(wc, α = -1.0)
    α < 0 && (α = αmax(wc))
    _fa, _fihp, _fohp = fa(wc, α), fihp(wc, α), fohp(wc, α)
    _fscp, _flcp, f_mc = fscp(wc, α), flcp(wc, α), η * fohp(wc, α)
    g = (_fa, _fihp, (1.0 - η) * _fohp + _fscp)   # core, inner, outer
    f_layers = sum(g)
    f_layers < 1.0e-10 && return (nothing, nothing)
    g[1] < 1.0e-10 && return (nothing, nothing)   # no anhydrous core

    C_outer, D_outer = outer_layer_props(wc, α)
    radii = layer_radii(g)

    sphere_C = LayeredSphere(radii, (C_anhyd, iso_C(C_inner), iso_C(C_outer)))
    sphere_D = LayeredSphere(radii, (Z2, iso_D(D_inner), iso_D(D_outer)))

    rC = RVE()
    add_phase!(rC, :PASTE, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_LD); fraction = :rest)   # SC: reference only
    add_phase!(rC, :LAYERS, sphere_C, Dict(:C => C_anhyd); fraction = f_layers)
    add_phase!(rC, :LCP, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_water); fraction = _flcp)
    add_phase!(rC, :MC, Ellipsoid(1.0, 1.0, 1.0), Dict(:C => C_crystal); fraction = f_mc)
    C_cp = homogenize(rC, SelfConsistent(), :C)

    rD = RVE()
    add_phase!(rD, :PASTE, Ellipsoid(1.0, 1.0, 1.0), Dict(:D => D_LD); fraction = :rest)
    add_phase!(rD, :LAYERS, sphere_D, Dict(:D => D_bulk); fraction = f_layers)
    add_phase!(rD, :LCP, Ellipsoid(1.0, 1.0, 1.0), Dict(:D => D_bulk); fraction = _flcp)
    add_phase!(rD, :MC, Ellipsoid(1.0, 1.0, 1.0), Dict(:D => Z2); fraction = f_mc)
    D_cp = homogenize(rD, SelfConsistent(), :D)

    return (E_nu(C_cp)[1], avg_D(D_cp))
end

detailed_model(0.4, 0.6)
```

```@example diffusion
plot_model(detailed_model, "Detailed model")
```

## Comparison of both models

Both predict, for a given ``w/c``, a **percolation threshold** in stiffness
near the observed setting degree and a **sharp drop** in diffusivity at
intermediate-to-high hydration, as the large capillary pores disconnect and
transport is forced through the poorly-diffusive gel. The engineering model is
faster but calibrated on mature paste; the detailed one follows experiment more
closely across the full hydration range [achourCBM2020](@cite).

```@example diffusion
wc = 0.4
ae, Ee, De = model_curves(engineering_model, wc)
ad, Ed, Dd = model_curves(detailed_model, wc)

pE = plot(; xlabel = "α", ylabel = "E_hom (GPa)", title = "Young modulus — w/c=$wc",
    legend = :topleft, framestyle = :box)
plot!(pE, ae, Ee; label = "engineering", lw = 2, ls = :dash)
plot!(pE, ad, Ed; label = "detailed", lw = 2)

pD = plot(; xlabel = "α", ylabel = "D_hom / D_bulk", yscale = :log10,
    title = "Chloride diffusivity — w/c=$wc", legend = :topright, framestyle = :box)
plot!(pD, ae, max.(De, 1.0e-8); label = "engineering", lw = 2, ls = :dash)
plot!(pD, ad, max.(Dd, 1.0e-8); label = "detailed", lw = 2)

plot(pE, pD; layout = (1, 2), left_margin = 8Plots.mm, bottom_margin = 8Plots.mm, size = (1000, 450))
```

Two published points check the chain end to end. The Young modulus of the
mature paste of Helmuth and Turk (``w/c = 0.4``, ``\alpha = 1``), on which the
hydrate modulus of the engineering model was calibrated, and the chloride
diffusivity measured by Caré (``w/c = 0.45``, ``\alpha = 0.81``), with the
predictions of both models as published (diffusivities in m²/s):

```@example diffusion
D_Care(model) = model(0.45, q("alpha_Care"))[2] * q("D_bulk")
(
    Helmuth_Turk = (engineering = engineering_model(0.4, 1.0)[1], measured = q("E_HT_wc04")),
    Care = (
        engineering = D_Care(engineering_model), engineering_paper = q("D_Care_engineering"),
        detailed = D_Care(detailed_model), detailed_paper = q("D_Care_detailed"),
        measured = q("D_Care_wc045"),
    ),
)
```

## Percolation diagrams: role of the inclusion shapes

The oblate/prolate aspect ratios of the engineering model are not free: they are
fixed by requiring the **elastic** and **diffusion** percolation thresholds to
fall at the porosities observed experimentally [achourCBM2020](@cite). For a
self-consistent two-phase medium of solid spheroids (aspect ratio ``\omega_s``,
``\mathbb C_s \neq 0``, impervious) and pore spheroids (``\omega_p``,
``\mathbb C_p = 0``, ``\boldsymbol{D}_p \neq 0``), both thresholds depend only on the
two shapes, not on the (non-zero) modulus values.

The **diffusion threshold** ``\varphi^{\mathrm{diff}}`` — the porosity above which the
pore network conducts — follows in closed form from the 2nd-order SC equation at
``\boldsymbol{D}^{\mathrm{hom}}\to 0^+``:

```math
\varphi^{\mathrm{diff}}
  = \frac{\operatorname{tr}\boldsymbol{Q}_s^{-1}}
         {\operatorname{tr}\boldsymbol{P}_p^{-1} + \operatorname{tr}\boldsymbol{Q}_s^{-1}},
\qquad
\boldsymbol{P}_p = \boldsymbol{P}(\omega_p,\boldsymbol{1}),\quad
\boldsymbol{Q}_s = \boldsymbol{1} - \boldsymbol{P}(\omega_s,\boldsymbol{1}).
```

The **elastic threshold** ``\varphi^{\mathrm{elas}}`` — the porosity above which the
solid skeleton loses rigidity, ``\mathbb C^{\mathrm{hom}}\to 0^+`` — reduces to a
coupled system in the solid fraction ``f_s`` and the Poisson ratio ``\nu`` of the
SC medium, involving the Hill tensor ``\mathbb P_s = \mathbb P(\omega_s,\mathbb
C(\nu))`` of the solid and the dual Hill tensor ``\mathbb Q_p = \mathbb C - \mathbb
C:\mathbb P_p:\mathbb C`` of the pore (with ``\mathbb C(\nu)`` the SC medium
normalized to unit Young modulus):

```math
\begin{aligned}
f_s &= \frac{\operatorname{tr}(\mathbb J : \mathbb Q_p^{-1})}
           {(1-2\nu)^2\operatorname{tr}(\mathbb J:\mathbb P_s^{-1})
            + \operatorname{tr}(\mathbb J:\mathbb Q_p^{-1})},
\\
f_s (1+\nu)^2 \operatorname{tr}(\mathbb K:\mathbb P_s^{-1})
   &= (1-f_s)\operatorname{tr}(\mathbb K:\mathbb Q_p^{-1}),
\end{aligned}
```

with ``\varphi^{\mathrm{elas}} = 1 - f_s``. These are exactly the relations of the
Echoes book [echoes](@cite); the two implementations agree to machine precision.

```@example diffusion
# Frobenius double-double contraction ⟨A,B⟩ = A_ijkl B_ijkl, matching the
# 6×6 Mandel `tr(A·B)` used in Echoes.
frob(A, B) = sum(Array(A) .* Array(B))
const 𝕁 = TensISO{3}(1.0, 0.0)
const 𝕂 = TensISO{3}(0.0, 1.0)

function bisect_root(f, lo, hi; n = 60)
    flo = f(lo)
    for _ in 1:n
        m = (lo + hi) / 2
        if flo * f(m) <= 0
            hi = m
        else
            lo = m; flo = f(lo)
        end
    end
    return (lo + hi) / 2
end

# Elastic percolation threshold φ_elas = 1 - f_s (pore fraction).
function φ_elas(ωs, ωp)
    Es, Ep = Ellipsoid(1.0, 1.0, ωs), Ellipsoid(1.0, 1.0, ωp)
    function invPQ(ν)
        C = iso_stiffness_E_nu(1.0, ν)
        iPs = inv(hill_tensor(Es, C))
        iQp = inv(second_hill_tensor(Ep, C))   # ℚ = ℂ − ℂ:ℙ:ℂ, dual Hill tensor of the pore
        return iPs, iQp
    end
    solf(iPs, iQp, ν) = (a = frob(𝕁, iPs); b = frob(𝕁, iQp); b / ((1 - 2ν)^2 * a + b))
    function eqν(ν)
        iPs, iQp = invPQ(ν)
        f = solf(iPs, iQp, ν)
        return f * (1 + ν)^2 * frob(𝕂, iPs) - (1 - f) * frob(𝕂, iQp)
    end
    ν = bisect_root(eqν, 0.0, 0.4)
    iPs, iQp = invPQ(ν)
    return 1 - solf(iPs, iQp, ν)
end

# Diffusion percolation threshold (pore fraction) — closed form.
# `hill_tensor` returns a 2nd-order `Tens`; `tr`, `inv` and tensor subtraction
# are intrinsic TensND operations, so no array materialization is needed.
function φ_diff(ωs, ωp)
    Pp = hill_tensor(Ellipsoid(1.0, 1.0, ωp), TensISO{3}(1.0))
    Ps = hill_tensor(Ellipsoid(1.0, 1.0, ωs), TensISO{3}(1.0))
    a = tr(inv(Pp))
    b = tr(inv(TensISO{3}(1.0) - Ps))
    return b / (a + b)
end

(elastic = round(100 * φ_elas(0.013, 6.0), digits = 1),
    diffusion = round(100 * φ_diff(0.013, 6.0), digits = 1))
```

The two thresholds, mapped over ``(\log_{10}\omega_s, \log_{10}\omega_p)``, with
the calibration points of the engineering model (``\star``) and of the C-S-H gel
(``\triangle``):

```@example diffusion
n = 51   # same grid as Echoes (51×51 over log₁₀ω ∈ [−3, 2])
logω = range(-3.0, 2.0; length = n)
ω = 10.0 .^ logω
Ze = [100 * φ_elas(ω[i], ω[j]) for j in 1:n, i in 1:n]   # rows = ωp, cols = ωs
Zd = [100 * φ_diff(ω[i], ω[j]) for j in 1:n, i in 1:n]

cal_s = (log10(0.013), log10(0.12))
cal_p = (log10(6.0), log10(1 / 0.12))

function threshold_panel(Z, title)
    p = contour(logω, logω, Z; fill = true, c = :viridis, levels = 12,
        xlabel = "log₁₀ ωs (solid)", ylabel = "log₁₀ ωp (pore)",
        title = title, colorbar_title = " φ (%)", framestyle = :box)
    scatter!(p, [cal_s[1]], [cal_p[1]]; m = :star5, ms = 9, c = :red, label = "eng.")
    scatter!(p, [cal_s[2]], [cal_p[2]]; m = :utriangle, ms = 7, c = :white, label = "gel")
    return p
end

plot(threshold_panel(Ze, "Elastic φ_elas (%)"),
    threshold_panel(Zd, "Diffusion φ_diff (%)");
    layout = (1, 2), left_margin = 8Plots.mm, bottom_margin = 8Plots.mm, size = (1000, 450))
```

The same two threshold maps as **interactive 3D surface plots** over
``(\log_{10}\omega_s, \log_{10}\omega_p)`` — rotate, zoom and hover to read
values, exactly as the Echoes book renders them with Plotly:

```@example diffusion
# `plotly_surface` comes from the shared figure helpers — it emits a `<div>` plus
# a `<script>` that pulls plotly.js in *through* require.js, which is what
# Documenter pages need (see scripts/common/docviz.jl for why).
include(joinpath(pkgdir(MeanFieldHomogenization), "scripts", "common", "docviz.jl"));

plotly_surface(logω, logω, Ze; title = "Elastic percolation threshold φ_elas (%)",
    zlabel = "φ_elas (%)", uid = "surf-phi-elas",
    xlabel = "log₁₀ ωs", ylabel = "log₁₀ ωp", colorbar_title = "φ (%)")
```

```@example diffusion
plotly_surface(logω, logω, Zd; title = "Diffusion percolation threshold φ_diff (%)",
    zlabel = "φ_diff (%)", uid = "surf-phi-diff",
    xlabel = "log₁₀ ωs", ylabel = "log₁₀ ωp", colorbar_title = "φ (%)")
```

The thin oblate solid (``\omega_s = 0.013``) percolates at a tiny solid
fraction, so the skeleton carries load up to ``\varphi^{\mathrm{elas}} \approx 93\%``
(early set, low ``\alpha``), while the prolate pores give
``\varphi^{\mathrm{diff}} \approx 66\%`` (late disconnection, high ``\alpha``): the
two thresholds are well separated, which is what reproduces both the early set
and the late diffusivity drop. The gel sits at ``\varphi^{\mathrm{elas}} \approx 64\%``
and ``\varphi^{\mathrm{diff}} \approx 17\%``, so at ``\varphi_{\mathrm{HD}} = 0.24`` it is
simultaneously load-bearing and diffusive — the prolate gel pores are what keep
``\boldsymbol{D}_{\mathrm{HD}} > 0``.

!!! note "Numerical agreement with Echoes"
    Evaluated with the compiled Echoes library, ``\varphi^{\mathrm{elas}}`` and
    ``\varphi^{\mathrm{diff}}`` at these points coincide with the values above to the
    third decimal (identical Poisson ratio at the elastic root), confirming that
    `MeanFieldHomogenization` and Echoes share the same Hill/dual-Hill kernels.

## Where to go next

The next application,
[Aging creep of solidifying cementitious materials](@ref app-aging-creep),
follows the paste in time: a phase that solidifies progressively, and an
effective relaxation kernel that depends on the age at loading. The behavior of the
self-consistent scheme near its percolation threshold, which both maps above
rest on, is examined on a porous solid in the tutorial
[Porous materials and the self-consistent trap](@ref tut-porous-materials), and
the same scheme is applied to transport in [Transport properties](@ref tut-transport).
