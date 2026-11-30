```@meta
EditURL = "../../../../scripts/114_ellipsoidal_cavities.jl"
```

# [Ellipsoidal cavities and their mixtures with cracks](@id app-ellipsoidal-cavities)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/114_ellipsoidal_cavities.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/114_ellipsoidal_cavities.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/114_ellipsoidal_cavities.jl`, runs it end to end.

!!! info "Before this page"
    [The Hill tensor of an ellipsoid](@ref th-hill-tensors) and the
    [compliance contribution](@ref th-cod-tensors) of a cavity, and the
    [Mori–Tanaka scheme](@ref th-scheme-mori-tanaka).

[kachanovAMR1994](@citet) review the moduli of solids with cavities of
various shapes. Their Section 5 gives the compressibility of one ellipsoidal
cavity and its limits, a flat crack, a sphere and a needle, and their
Section 7 the moduli of a solid holding spherical pores and penny-shaped
cracks together, in the Mori–Tanaka scheme. This page recomputes both with
the package, for ellipsoids whose three axes differ as well, and compares
the schemes on the mixture.

````@example ellipsoidal_cavities
using MeanFieldHomogenization
using TensND
using ForwardDiff
using Printf
using Plots
using JSON
gr();
nothing #hide
````

## The compressibility of one cavity

A cavity of volume ``V_{\mathrm{cav}}`` in a volume ``V`` of an isotropic matrix
(``E_0``, ``\nu_0``) adds to the strain under a stress ``\boldsymbol\sigma`` the
term ``(V_{\mathrm{cav}}/V)\,\mathbb H:\boldsymbol\sigma``, ``\mathbb H`` its
compliance contribution per unit volume fraction
([`compliance_contribution`](@ref)). Under a pressure ``q``,
``\boldsymbol\sigma = q\,\boldsymbol 1``, the volume change is
``\Delta\varepsilon_{ii} = (V_{\mathrm{cav}}/V)\,(\boldsymbol 1:\mathbb H:\boldsymbol 1)\,q``.
The article plots it in the dimensionless form
``V E_0\,\Delta\varepsilon_{ii}/(4\pi a^3 q)``, ``a`` a length of the cavity. For an
ellipsoid of semi-axes ``a_1, a_2, a_3``, ``V_{\mathrm{cav}} = 4\pi a_1a_2a_3/3``, and

````@example ellipsoidal_cavities
C₀(E, ν) = TensISO{3}(E / (1 - 2ν), E / (1 + ν))                    ## 3k 𝕁 + 2μ 𝕂
const 𝟏 = TensISO{3}(1.0)
volume_change(cavity, E, ν) = 𝟏 ⊡ compliance_contribution(cavity, 0 * C₀(E, ν), C₀(E, ν)) ⊡ 𝟏
compressibility(a₁, a₂, a₃, a; E = 1.0, ν) = a₁ * a₂ * a₃ / (3a^3) * E * volume_change(Ellipsoid(a₁, a₂, a₃), E, ν)
nothing #hide
````

is that quantity. The article does not print the Poisson ratio of its
Fig. 8. Its dotted line, the sphere of the volume of the cavity, is the line
``\lambda`` itself; eq. (5.9) gives the sphere
``\tfrac32(1-\nu_0)\,\lambda``, which is ``\lambda`` for ``\nu_0 = 1/3``, the value
used here.

````@example ellipsoidal_cavities
paper = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "kachanovAMR1994.json"))
ν₀ = paper["quantities"]["nu0"]["value"]
ratios = [row["a1_over_a2"] for row in paper["tables"]["figure_8a"]]
nothing #hide

Main.show_literature("kachanovAMR1994") # hide
````

**Spheroids and triaxial ellipsoids.** The first family of shapes keeps
``a = \sqrt{a_1a_2}`` and varies ``\lambda = a_3/a``: the spheroid
``a_1 = a_2``, and the triaxial ellipsoids ``a_1 = a_2/2`` and ``a_1 = a_2/4``,
of the same cross-section ``\pi a_1a_2``.

````@example ellipsoidal_cavities
λs = range(0.02, 2.0; length = 100)
shape(λ, r) = (sqrt(r), 1 / sqrt(r), λ)                              ## a₁/a₂ = r, a₁a₂ = 1
p = plot(; xlabel = "λ = a₃/a", ylabel = "V E₀ Δεᵢᵢ / (4π a³ q)", legend = :topleft, size = (620, 380))
for (r, label) in zip(ratios, ("spheroid a₁ = a₂", "a₁ = a₂/2", "a₁ = a₂/4"))
    plot!(p, λs, [compressibility(shape(λ, r)..., 1.0; ν = ν₀) for λ in λs]; lw = 2, label)
end
plot!(p, λs, 1.5 * (1 - ν₀) .* λs; ls = :dot, color = :black, label = "sphere of the same volume, eq. (5.9)")
scatter!(p, [0.0], [16 * (1 - ν₀^2) / (12π)]; color = :black, label = "penny crack, eq. (5.11)")
````

The sphere of the same volume is stiffer than every other shape. Near the
crack limit, the triaxial shapes are stiffer than the spheroid of the same
cross-section, as an elliptical crack is stiffer than a circular one of the
same area; further from it, the order reverses. The three limits of the
article are recovered by the package:

````@example ellipsoidal_cavities
limits = [
    ("sphere, eq. (5.9)", compressibility(1.0, 1.0, 1.0, 1.0; ν = ν₀), 9(1 - ν₀) / 2 / 3),
    ("penny crack, eq. (5.11)", compressibility(1.0, 1.0, 1.0e-6, 1.0; ν = ν₀), 16 * (1 - ν₀^2) / (12π)),
    ("needle, eq. (5.14)", compressibility(1.0, 1.0, 1.0e6, 1.0e2; ν = ν₀), (5 - 4ν₀) / 3),
]
for (name, computed, published) in limits
    @printf "%-26s computed %.6f   article %.6f\n" name computed published
end
````

(The needle is normalized by the radius ``a`` of the sphere of its volume, as
in the article's Fig. 8b.)

**Near the sphere and near the crack.** The article states that a slightly
deformed sphere has the compressibility of the sphere of the same volume,
and a slightly inflated penny crack that of the crack, both to within small
quantities of the first order in the deformation. Automatic differentiation
gives that first-order term exactly. At constant volume, the spheroid of
semi-axes ``a(1+\delta)^{-1/3}``, ``a(1+\delta)^{-1/3}``, ``a(1+\delta)^{2/3}``:

````@example ellipsoidal_cavities
at_volume(δ) = compressibility((1 + δ)^(-1 / 3), (1 + δ)^(-1 / 3), (1 + δ)^(2 / 3), 1.0; ν = ν₀)
ForwardDiff.derivative(at_volume, 0.0)
````

The first-order term vanishes: the sphere is stationary among the ellipsoids
of its volume, a minimum of the compressibility. For the crack, the
derivative with respect to ``\lambda`` of the dimensionless compressibility of
the spheroid, near ``\lambda = 0``:

````@example ellipsoidal_cavities
[ForwardDiff.derivative(λ -> compressibility(1.0, 1.0, λ, 1.0; ν = ν₀), λ) for λ in (1.0e-2, 1.0e-3, 1.0e-4)]
````

It tends to about 0.0124: the inflation changes the compressibility at first
order, by about 3 % of the crack value per unit ``\lambda``, a small quantity of
the first order as the article says.

**Near the needle.** The second family keeps the volume ``4\pi a^3/3`` of the
cavity and varies ``\lambda = a_1/a_3``, ``a_1 = a_2``: from the sphere
(``\lambda = 1``) to the needle (``\lambda \to 0``).

````@example ellipsoidal_cavities
needle_shape(λ) = (λ^(1 / 3), λ^(1 / 3), λ^(-2 / 3))
λn = range(1.0e-3, 0.6; length = 80)
plot(
    λn, [compressibility(needle_shape(λ)..., 1.0; ν = ν₀) for λ in λn]; lw = 2, label = "prolate spheroid",
    xlabel = "λ = a₁/a₃", ylabel = "V E₀ Δεᵢᵢ / (4π a³ q)", size = (620, 340)
)
hline!([(5 - 4ν₀) / 3]; ls = :dash, color = :black, label = "needle, eq. (5.14)")
````

## Spherical pores and penny cracks together

A matrix holds spherical pores, of porosity ``p``, and penny-shaped cracks of
density ``\rho = N a^3/V``. In the Mori–Tanaka scheme, eqs. (7.14)–(7.15) of
the article give, for cracks randomly oriented,

```math
\frac{E_0}{E} = 1 + \frac{p}{1-p}\,\frac{3(1-\nu_0)(9+5\nu_0)}{2(7-5\nu_0)}
  + \frac{\rho}{1-p}\,\frac{8(1-\nu_0^2)(10-3\nu_0)}{45(1-\nu_0/2)} ,
```

and eqs. (7.16)–(7.17), for cracks normal to ``\underline e_3``,

```math
\begin{aligned}
\frac{E_0}{E_3} &= 1 + \frac{p}{1-p}\,\frac{3(1-\nu_0)(9+5\nu_0)}{2(7-5\nu_0)} + \frac{\rho}{1-p}\,\frac{16}{3}(1-\nu_0^2),\\
\frac{G_0}{G_{13}} &= 1 + \frac{p}{1-p}\,\frac{15(1-\nu_0)}{7-5\nu_0} + \frac{\rho}{1-p}\,\frac{8(1-\nu_0)}{3(1-\nu_0/2)} .
\end{aligned}
```

The coefficient of the pores in ``G_{13}`` is the one that the potential
(7.16) of the same section gives for a shear ``\sigma_{13} = \tau``:
``\operatorname{tr}(\boldsymbol\sigma\cdot\boldsymbol\sigma) = 2\tau^2`` and ``\operatorname{tr}\boldsymbol\sigma = 0`` make the
pore term ``15\,p\,(1-\nu_0^2)\,\tau^2/((7-5\nu_0)E_0)/(1-p)``, equal to
``\tau^2/2`` times the change of ``1/G_{13}``, hence ``15(1-\nu_0)/(7-5\nu_0)`` in
``G_0/G_{13}``, the classical value for spherical pores. Eq. (7.17) prints
``15(1-\nu_0)/(2(7-5\nu_0))``.

The factor ``1/(1-p)`` holds the interactions: the pores raise the stress in
the matrix, hence the opening of the cracks, while the cracks, of no volume,
leave the factor of the pores unchanged. The package builds the same cell:

````@example ellipsoidal_cavities
function mixture(p, ρ; parallel = false, ν = ν₀)
    rve = RVE()
    add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C₀(1.0, ν)); fraction = :rest)
    add_phase!(rve, :pores, Ellipsoid(1.0), Dict(:C => 0 * C₀(1.0, ν)); fraction = p)
    if parallel
        add_phase!(rve, :cracks, PennyCrack(1.0), Dict(:C => C₀(1.0, ν)); density = ρ)
    else
        add_phase!(rve, :cracks, PennyCrack(1.0), Dict(:C => C₀(1.0, ν)); density = ρ, symmetrize = :iso)
    end
    return rve
end
pores(p, ν) = p / (1 - p)
E_random(p, ρ; ν = ν₀) = 1 / (1 + pores(p, ν) * 3(1 - ν) * (9 + 5ν) / (2(7 - 5ν)) + ρ / (1 - p) * 8(1 - ν^2) * (10 - 3ν) / (45(1 - ν / 2)))
E3_parallel(p, ρ; ν = ν₀) = 1 / (1 + pores(p, ν) * 3(1 - ν) * (9 + 5ν) / (2(7 - 5ν)) + ρ / (1 - p) * 16 / 3 * (1 - ν^2))
G13_parallel(p, ρ; ν = ν₀) = 1 / (2(1 + ν)) / (1 + pores(p, ν) * 15(1 - ν) / (7 - 5ν) + ρ / (1 - p) * 8(1 - ν) / (3(1 - ν / 2)))
nothing #hide
````

The Young modulus of the random mixture is read on the isotropic estimate;
``E_3`` and ``G_{13}`` of the parallel one on its compliance, ``1/S_{3333}`` and
``1/(4S_{1313})``:

````@example ellipsoidal_cavities
young(C) = first(TensND.E_nu(TensND.best_fit_iso(C)))
compliance_of(C) = TensND.canonical_components(inv(C))
gaps = map(Iterators.product((0.0, 0.1, 0.3), (0.0, 0.1, 0.3))) do (p, ρ)
    E = young(homogenize(mixture(p, ρ), MoriTanaka()))
    S = compliance_of(homogenize(mixture(p, ρ; parallel = true), MoriTanaka()))
    max(abs(E / E_random(p, ρ) - 1), abs(1 / S[3, 3, 3, 3] / E3_parallel(p, ρ) - 1), abs(1 / (4S[1, 3, 1, 3]) / G13_parallel(p, ρ) - 1))
end
maximum(gaps)
````

The package recovers these formulas to the rounding of the arithmetic, for
every porosity and crack density tried.

## The schemes on the mixture

The Mori–Tanaka scheme takes the matrix as the medium around every
heterogeneity. The self-consistent scheme takes the effective medium itself,
and the differential scheme adds the pores and the cracks by small steps,
each into the medium the previous ones made. For a background porosity of
0.2:

````@example ellipsoidal_cavities
ρs = range(0.0, 0.4; length = 21)
p_bg = 0.2
schemes = (("Mori–Tanaka", MoriTanaka()), ("self-consistent", SelfConsistent()), ("differential", DifferentialScheme()))
plot(; xlabel = "crack density ρ", ylabel = "E / E₀", legend = :topright, size = (620, 380), title = "porosity 0.2, random cracks", titlefontsize = 10)
for (name, scheme) in schemes
    plot!(ρs, [young(homogenize(mixture(p_bg, ρ), scheme)) for ρ in ρs]; lw = 2, label = name)
end
plot!(ρs, [young(homogenize(mixture(0.0, ρ), MoriTanaka())) for ρ in ρs]; ls = :dot, color = :black, label = "Mori–Tanaka, no pores")
````

The three schemes start from different moduli of the porous matrix and
separate further as cracks are added: the self-consistent estimate falls
fastest, the differential one less, and Mori–Tanaka, whose interactions are
those of the factor ``1/(1-p)``, stays the stiffest. In that scheme, the
compliance that the cracks add, ``E_0/E`` with the cracks minus ``E_0/E``
without them, is ``1/(1-p)`` times the one they add alone:

````@example ellipsoidal_cavities
added(p) = 1 / young(homogenize(mixture(p, 0.4), MoriTanaka())) - 1 / young(homogenize(mixture(p, 0.0), MoriTanaka()))
(with_pores = added(p_bg), alone = added(0.0), ratio = added(p_bg) / added(0.0), one_over_1_minus_p = 1 / (1 - p_bg))
````

## Where to go next

- [Fluid-filled pores](@ref app-fluid-filled-pores): the same cavities
  saturated with a fluid, their pressure and the Skempton coefficient.
- [Prismatic pores with corners](@ref app-conformal-holes): the cavities of
  Section 3 of the article, of polygonal cross-sections.
- [Concave pores: superspheres and superspheroids](@ref app-concave-pores):
  the next application, cavities that no ellipsoid describes.

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

