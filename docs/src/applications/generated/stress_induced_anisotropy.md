```@meta
EditURL = "../../../../scripts/113_stress_induced_anisotropy_cracks.jl"
```

# [Anisotropy induced by a stress through the closure of cracks](@id app-stress-induced-anisotropy)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/113_stress_induced_anisotropy_cracks.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/113_stress_induced_anisotropy_cracks.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/113_stress_induced_anisotropy_cracks.jl`, runs it end to end.

!!! info "Before this page"
    [Cracks seen as fractures](@ref th-fracture-stress-induced), section 4,
    which derives the coefficients computed here, the
    [law of a rock whose cracks close](@ref ml-theory-closing-cracks), and the
    [third-order elasticity](@extref TensND th-third-order) of TensND, which
    defines the same coefficients for an intact solid.

A uniaxial compression makes a rock anisotropic: the waves that travel along
the stress speed up more than those that cross it, and the shear wave that
crosses the stress splits. [johnsonJGR1996](@citet) measure the effect by two
coefficients, ``a_P`` for the P waves and ``b_S`` for the splitting, and find
them, for rocks, larger than for metals and glass by one to four orders of
magnitude. This page computes them for a rock whose cracks close under the
stress, then compares the ratio ``a_P/b_S`` that the closure of cracks predicts
with the ratios of their table.

````@example stress_induced_anisotropy
using MeanFieldHomogenization
using TensND
using JSON
using Printf
using Plots
gr();
nothing #hide
````

## A rock with cracks of every orientation

The rock is that of the [example of the closing-crack law](@ref ml-ex-closing-cracks),
a solid of bulk modulus 40 GPa and shear modulus 25 GPa whose cracks close with
an exponential distribution of closure stresses of mean ``\sigma_c`` = 20 MPa.
Its cracks now have every orientation: 13 families whose normals and weights
are those of Lebedev's rule of 26 points on the sphere (one normal for each pair
of opposite points). The rule integrates exactly the polynomials of degree 7
of the normal, and the coefficients at a pressure involve averages of degree 6
only ([§4 of the theory](@ref th-fracture-stress-induced)): the 13 families
give the same coefficients as cracks spread evenly over all orientations.
The total density, with every crack open, is 0.3.

````@example stress_induced_anisotropy
function lebedev_normals()
    s2, s3 = 1 / sqrt(2), 1 / sqrt(3)
    axes = [([1.0, 0, 0], 2 / 21), ([0, 1.0, 0], 2 / 21), ([0, 0, 1.0], 2 / 21)]
    edges = [(s2 * v, 8 / 105) for v in ([1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1], [0, 1, 1], [0, 1, -1])]
    corners = [(s3 * v, 9 / 140) for v in ([1, 1, 1], [1, 1, -1], [1, -1, 1], [1, -1, -1])]
    return vcat(axes, edges, corners)
end

K₀, μ₀, σc, ε₀ = 40.0e3, 25.0e3, 20.0, 0.3                      # MPa
C₀ = TensISO{3}(3K₀, 2μ₀)
rve = RVE()
add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C₀); fraction = :rest)
for (i, (n, w)) in enumerate(lebedev_normals())
    crack = PennyCrack(1.0; euler_angles = (acos(n[3]), atan(n[2], n[1])))
    add_phase!(rve, Symbol(:F, i), crack, Dict(:C => C₀); density = ε₀ * w)
end
rock(scheme) = ClosingCrackPoroelasticity(rve; scheme, closure = ExponentialClosure(σc))
nothing #hide
````

## The coefficients under a confinement

At a confining pressure ``p_0`` (the effective stress
``\boldsymbol\Sigma' = -p_0\,\boldsymbol 1``), [`acoustoelastic_coefficients`](@ref MeanFieldHomogenization.MaterialLaws.TensND.acoustoelastic_coefficients(::MeanFieldHomogenization.MaterialLaws.ClosingCrackLaw, ::MeanFieldHomogenization.MaterialLaws.TensND.AbstractTens{2, 3}))
differentiates the drained wave moduli with respect to a compression added
along ``\underline e_3``, through the closure of every family and the
homogenization. Without interaction (`DiluteDual`), the theory gives the
closed forms of §4, computed here from ``\kappa = h\,\varepsilon_0\,e^{-p_0/\sigma_c}/\sigma_c``
and the moduli of the cracked rock:

````@example stress_induced_anisotropy
function closure_coefficients(p₀)
    E, ν = 9K₀ * μ₀ / (3K₀ + μ₀), (3K₀ - 2μ₀) / (2 * (3K₀ + μ₀))
    εo, h = ε₀ * exp(-p₀ / σc), 32 * (1 - ν^2) / (3 * (2 - ν) * E)
    K = 1 / (1 / K₀ + 3h * εo * (1 / 3 - ν / 6))
    μ = 1 / (1 / μ₀ + 2h * εo * (1 / 3 - ν / 15))
    λ, κ = K - 2μ / 3, εo * h / σc
    a_P = -2κ * μ / 15 * (λ * (2 - ν) + μ * (2 - 6ν / 7)) / (λ + 2μ)
    b_S = -2κ * μ * (1 / 30 - ν / 105)
    return (; a_P, b_S)
end

p₀s = range(2.0, 60.0; length = 30)
Σ(p₀) = -p₀ * TensND.tens_Id2(3, Float64)
dilute = [acoustoelastic_coefficients(rock(DiluteDual()), Σ(p)) for p in p₀s]
sc = [acoustoelastic_coefficients(rock(SelfConsistent()), Σ(p)) for p in p₀s[1:3:end]]
closed = closure_coefficients.(p₀s)
maximum(abs, [d.a_P / c.a_P - 1 for (d, c) in zip(dilute, closed)])
````

The `DiluteDual` estimate and the closed forms agree to the rounding of the
arithmetic. The coefficients are in ``\mathrm{MPa}^{-1}``; they are plotted in
``\mathrm{GPa}^{-1}``, the unit of the table of Johnson and Rasolofosaon:

````@example stress_induced_anisotropy
p1 = plot(
    p₀s, [1.0e3 * d.a_P for d in dilute]; lw = 2, label = "DiluteDual",
    xlabel = "confining pressure p₀ (MPa)", ylabel = "a_P (1/GPa)", title = "P waves"
)
scatter!(p1, p₀s[1:3:end], [1.0e3 * s.a_P for s in sc]; label = "SelfConsistent")
p2 = plot(
    p₀s, [1.0e3 * d.b_S for d in dilute]; lw = 2, label = "DiluteDual",
    xlabel = "confining pressure p₀ (MPa)", ylabel = "b_S (1/GPa)", title = "S-wave splitting"
)
scatter!(p2, p₀s[1:3:end], [1.0e3 * s.b_S for s in sc]; label = "SelfConsistent")
plot(p1, p2; layout = (1, 2), size = (780, 320), legend = :bottomright, left_margin = 3Plots.mm, bottom_margin = 4Plots.mm)
````

Both coefficients are negative, as for the rocks of the table, and of the
order of those of the granite, a few ``\mathrm{GPa}^{-1}``. They vanish as the confinement closes the
cracks: only the cracks still open, and about to close, make the velocities
depend on the stress. The interactions, through the self-consistent estimate,
raise the magnitude by about a quarter at low confinement, where most cracks
are open, and matter less as the cracks close.

## The ratio of the two coefficients

Both coefficients are proportional to ``\kappa``, which holds the density, the
pressure and the law of closure. Their ratio holds none of them:

```math
\frac{a_P}{b_S} = \frac{\lambda(2 - \nu_0) + \mu\,(2 - 6\nu_0/7)}{15\,(\lambda + 2\mu)\,(1/30 - \nu_0/105)} ,
```

``\lambda`` and ``\mu`` the Lamé moduli of the rock at the reference state,
``\nu_0`` the Poisson ratio of its matrix. It can be compared with the
measurements without knowing the cracks. Table 1 of [johnsonJGR1996](@citet)
gives, for each rock, the moduli ``K``, ``\mu`` at the reference state and
the two coefficients:

````@example stress_induced_anisotropy
lit = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "johnsonJGR1996.json"))
Main.show_literature("johnsonJGR1996") # hide
nothing #hide
````

The closure law here is drained: the comparison keeps the dry rocks of the
table (the metal and the glass have no cracks, and the saturated sandstone
does not drain at the frequencies of the measurement). For every rock the
table gives both coefficients predicted from the third-order constants fitted
on the measurements; ``a_P`` was measured on the granite only. The ratio is
taken between predicted values, and between measured values where both exist.

````@example stress_induced_anisotropy
function table_ratio(row, kind)
    a, b = row["a_P $kind (1/GPa)"], row["b_S $kind (1/GPa)"]
    return a === nothing || b === nothing ? "  – " : @sprintf("%4.2f", a / b)
end
dry = filter(r -> r["material"] in ("Barre granite", "Dry F32 Fontainebleau sandstone", "Dry F32, thermally cracked", "Dry D82 marble"), lit["tables"]["table_1"])
function closure_ratio(K, μ, ν₀)
    λ = K - 2μ / 3
    return (λ * (2 - ν₀) + μ * (2 - 6ν₀ / 7)) / (15 * (λ + 2μ) * (1 / 30 - ν₀ / 105))
end
for r in dry
    @printf(
        "%-34s a_P/b_S = %s predicted, %s measured (table)   %4.2f to %4.2f (closure, ν₀ from 0.35 to 0.1)\n",
        r["material"], table_ratio(r, "predicted"), table_ratio(r, "measured"),
        closure_ratio(r["K (GPa)"], r["mu (GPa)"], 0.35), closure_ratio(r["K (GPa)"], r["mu (GPa)"], 0.1)
    )
end
````

The closure of cracks gives a ratio from 2.0 to 2.5 for every rock and any
Poisson ratio of the matrix, where the table gives between 3.5 and 5.5.
The model that leads to the closed form has its own assumptions, each of which
acts on the ratio: circular cracks, whose normal and tangential compliances
keep the ratio ``1 - \nu_0/2``; no friction on the closed cracks and no
sliding of the open ones; an even distribution of orientations; no
interaction; and no third-order elasticity of the minerals. The comparison
says that the closure of such cracks alone does not reproduce the ratios that
the table reports.

## Where to go next

- [Cracks seen as fractures](@ref th-fracture-stress-induced), §4: the
  derivation of the coefficients and of their ratio.
- [Nonlinear poroelasticity of a cracked rock](@ref ml-ex-closing-cracks):
  the law used here, its loadings and the velocities it gives under
  confinement and under a deviatoric stress.
- [Stress-induced anisotropy](@extref TensND tut-stress-anisotropy)
  in TensND: the same coefficients for an intact solid of third-order
  elasticity.
- [Viscoelastic complex modulus of a bituminous mixture](@ref app-bituminous):
  the next application, which turns to time-dependent behavior.

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

