# [Cracks and crack density](@id tut-cracks)

!!! info "Before this page"
    The tutorial [Hill polarization tensors in practice](@ref tut-hill-tensors),
    whose flattened spheroid is the volume-bearing ancestor of the crack, and
    the theory page
    [Crack opening displacement and compliance](@ref th-cod-tensors), where the
    tensor ``\boldsymbol{B}`` and the compliance contribution used below are
    derived.

Cracks are inclusions with **zero volume** — a pore flattened to a
surface. `MeanFieldHomogenization` handles them with the same [`RVE`](@ref)/
[`homogenize`](@ref) machinery as ordinary inclusions, but parameterized
by **crack density** instead of volume fraction, and characterized by a
**crack-opening-displacement (COD) tensor** rather than an Eshelby
tensor.

## The crack-opening-displacement tensor

For a flat crack in an infinite matrix ``\mathbb{C}_0``, the
displacement jump across the crack faces under remote stress is linear
in that stress through the COD tensor **B**:

```@example tutcracks
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using Plots
gr();

E, ν = 30.0, 0.2
k_m, μ_m = E / (3 * (1 - 2ν)), E / (2 * (1 + ν))
C0 = iso_stiffness(k_m, μ_m)

pc = PennyCrack(1.0)
B = cod_tensor(pc, C0)
B[3, 3]   # normal-opening component, crack-local frame
```

`B` depends only on the matrix stiffness and the crack's *shape*
(circular penny, elliptic, or ribbon) — not on its size, which enters
separately through the **crack density**.

## From size to density: the compliance contribution

A single crack contributes an increment to the macroscopic compliance
proportional to its size. For a population of ``N`` non-interacting
penny cracks per unit volume, each of radius ``a``, the (dimensionless)
**crack density** is ``\varepsilon = N a^3`` (Budiansky–O'Connell); for elliptic
cracks of semi-axes ``a \ge b`` it is ``\varepsilon = N a b^2``, consistent with
``\boldsymbol{B}`` normalized by the half-width ``b``. The dilute compliance correction of
penny and elliptic cracks is

```math
\Delta\mathbb{S} = \frac{4\pi}{3}\,\varepsilon\,\mathbb{H}, \qquad
\mathbb{H} = \tfrac{3}{4}\,\underline{n}\stackrel{s}{\otimes}\boldsymbol{B}\stackrel{s}{\otimes}\underline{n},
```

[kachanov1992, kachanov1993](@citet); a ribbon of half-width ``b`` has the density
``\varepsilon = N b^2`` per unit area and the factors ``\pi`` and ``2/\pi`` instead
([`delta_inverse_property`](@ref)). ``\mathbb{H}`` is the
**size-independent compliance contribution tensor**
([`inverse_property_contribution`](@ref)), computed once from `B` and the
crack normal ``\underline{n}``, and reused unchanged across an entire
crack population that shares the same orientation and shape.

```@example tutcracks
H = inverse_property_contribution(pc, C0)
ΔS = delta_inverse_property(pc, H, 0.05)   # ε = 0.05
nothing # hide
```

## Cracks in an RVE — the `density` keyword

Rather than assembling `ΔS` by hand, [`add_phase!`](@ref) accepts a
crack geometry with a `density` keyword in place of `fraction`; the
scheme machinery then computes the appropriate contribution internally
for whichever scheme is requested:

```@example tutcracks
function build(ε)
    r = RVE(; distribution_shape = Ellipsoid(1.0))
    add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => C0); fraction = :rest)
    add_phase!(r, :CRACK, PennyCrack(1.0), Dict(:C => C0); density = ε, symmetrize = IsoSymmetrize())
    return r
end
crack_density(build(0.05), :CRACK)
```

`distribution_shape = Ellipsoid(1.0)` gives the cell the spherical
distribution of the inclusions that the Ponte Castañeda–Willis and Maxwell
schemes need ([Distribution shape](@ref man-distribution-shape)); the other
schemes ignore it. `symmetrize = IsoSymmetrize()` declares a **uniform spatial
distribution of crack orientations** (see the
[porous benchmark tutorial](@ref tut-porous-benchmark) for the same
keyword on ordinary inclusions), so the macroscopic effect of an
isotropically-oriented crack population is itself isotropic.

Note: [`SelfConsistent`](@ref) refuses a crack family of a single
orientation (its strain-concentration tensor becomes singular for a phase
with no volume and no orientation average); with an isotropic or
transversely isotropic distribution both self-consistent forms run, and
[`AsymmetricSelfConsistent`](@ref) takes any. See the
[cracks manual page](@ref man-cracks) for the full API, including
finite interface stiffness (spring-like faces).

## Effective modulus vs. crack density

```@example tutcracks
εs = collect(range(0.0, 0.3; length = 20))
schemes = [
    (MoriTanaka(), "MoriTanaka", :black),
    (AsymmetricSelfConsistent(; select_best = true), "AsymmetricSelfConsistent", :purple),
    (DifferentialScheme(; nsteps = 100), "Differential", :orange),
    (PonteCastanedaWillis(), "PCW", :green),
]

plt = plot(;
    xlabel = "crack density ε", ylabel = "effective bulk modulus k",
    legend = :bottomleft, framestyle = :box, size = (760, 480),
)
for (sch, label, color) in schemes
    ks = [k_mu(best_fit_iso(homogenize(build(ε), sch, :C)))[1] for ε in εs]
    plot!(plt, εs, ks; label = label, color = color, lw = 2)
end
plt
```

Stiffness decreases monotonically with crack density for every scheme,
as expected — but at different rates: `AsymmetricSelfConsistent`
degrades fastest because it lets cracks interact through a softening
effective medium, exactly as the self-consistent porous estimate did
in [an earlier tutorial](@ref tut-porous-materials). Crack density plays
the same qualitative role here that porosity played there; what differs
is the *shape* (a surface rather than a volume) entering the
concentration tensor.

## Where to go next

The ``\mathbb{H}`` above is built from ``\boldsymbol{B}`` by the factor ``3/4``
[proved on the theory page](@ref th-cod-compliance).
[Two approaches to a crack](@ref tut-crack-routes) computes it independently, from
the Hill tensor of a flattening ellipsoid, and checks that factor in anisotropic
matrices. The cracks above are averaged over all orientations.
[Crack distributions: isotropic or parallel](@ref tut-crack-distributions)
compares that rule with a family of parallel cracks at the same density, and
follows both self-consistent forms to their percolation thresholds. The crack
shapes, the `density` keyword and the opening laws other than the free crack are
documented in [Cracks](@ref man-cracks) of the manual.
