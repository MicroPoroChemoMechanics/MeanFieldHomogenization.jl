```@meta
EditURL = "../../../../scripts/material_laws/16_closing_cracks.jl"
```

# [Nonlinear poroelasticity of a cracked rock](@id ml-theory-closing-cracks)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/material_laws/16_closing_cracks.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/material_laws/16_closing_cracks.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/material_laws/16_closing_cracks.jl`, runs it end to end.

A rock that contains microcracks is soft under a small confinement and stiffens
as the confinement grows, because its cracks close one after the other. The
same mechanism makes its Biot coefficient decrease with the confinement: a
closed crack no longer stores fluid, and no longer transmits the pore pressure
to the solid. [walsh1965](@citet) explained the nonlinear compressibility of
rocks in this way. [deude2002](@citet) put it in a micromechanical setting of
nonlinear poroelasticity. This page derives the law that MeanFieldHomogenization
builds from the linear poroelasticity of the cracked solid.
[The example below](@ref ml-ex-closing-cracks) runs it.

## The linear poroelastic solid at given open cracks

The rock is an elastic solid of stiffness ``\mathbb{C}_s``, containing families
of penny-shaped cracks that an incompressible fluid saturates. Family ``i`` has
the normal ``\underline{n}_i`` and, when all its cracks are open, the density
``d_i``. As long as the set of open cracks does not change, the rock is a linear
poroelastic solid [coussy2004](@cite). Its drained stiffness
``\mathbb{C}^{\mathrm{hom}}`` is that of the solid with the open cracks, from any
scheme of the package. Its Biot tensor and Biot modulus follow from
``\mathbb{C}^{\mathrm{hom}}`` and ``\mathbb{C}_s`` (see
[Poromechanics](@ref manual-poromechanics)):

```math
\boldsymbol{B} = \boldsymbol{1}:\big(\mathbb{I} - \mathbb{S}_s:\mathbb{C}^{\mathrm{hom}}\big),
\qquad
\frac{1}{M} = \boldsymbol{1}:\mathbb{S}_s:(\boldsymbol{B} - \phi\,\boldsymbol{1}),
```

``\mathbb{S}_s`` being the compliance of the solid and ``\phi`` the porosity
that the fluid occupies, here the volume of the cracks, small for thin cracks.
The cracks make ``\mathbb{C}^{\mathrm{hom}}`` softer and ``\boldsymbol{B}`` larger.

## What closes the cracks

The loading of the saturated rock is the macroscopic stress
``\boldsymbol{\Sigma}`` and the pore pressure ``p``. It splits into two problems.
In the first, the pore pressure ``p`` acts everywhere: on the faces of the cracks
and in the pores, and, through a stress ``-p\,\boldsymbol{1}``, on the solid. This
field is uniform; it carries no concentration at the tips of the cracks and
cannot open or close them. The second problem is that of the dry rock under the
**Terzaghi effective stress**

```math
\boldsymbol{\Sigma}' = \boldsymbol{\Sigma} + p\,\boldsymbol{1},
```

and that problem alone opens and closes the cracks. This argument, which the
fractured-rock material of [barthelemyARMA2011](@citet) already rests on, holds
whatever the stiffness of the solid. It is the effective stress of the
closure. The deformation obeys another one, the Biot effective stress
``\boldsymbol{\Sigma} + p\,\boldsymbol{B}``, as the rate equations below show: a
pore pressure reopens the cracks fully, but deforms the rock only through
``\boldsymbol{B}``.

A flat crack of aspect ratio ``\omega`` closes when the compressive normal
traction on its plane reaches a stress proportional to ``\omega`` (and to the
stiffness of the solid). A family is a population of cracks of various aspect
ratios, so that the thinner ones close first. Under the normal effective traction
``\sigma_{n,i} = \underline{n}_i\cdot\boldsymbol{\Sigma}'\cdot\underline{n}_i``, a
fraction ``f_i(\sigma_{n,i})`` of its cracks remains open, and its open density
is ``d_i\,f_i(\sigma_{n,i})``. The fraction depends on the distribution of the
aspect ratios; an exponential distribution of the closure stresses, of mean
``\sigma_c``, gives

```math
f(\sigma_n) = \exp\Big(-\frac{\langle -\sigma_n\rangle}{\sigma_c}\Big),
```

[`ExponentialClosure`](@ref): every crack is open in tension, and a fraction
``1/e`` of them remains open under a compression ``\sigma_c``. A closed crack
transmits both normal and shear tractions, as in the fractured-rock material.

## The rate equations

During a small increment of the loading, the cracks open at that moment behave
as in the linear solid, and a crack that closes stops contributing to the next
increments. The rates are therefore those of the linear solid with the current
open densities:

```math
\dot{\boldsymbol{\Sigma}}' = \mathbb{C}^{\mathrm{hom}}(\boldsymbol{\Sigma}'):\dot{\boldsymbol{E}} + \dot p\,\big(\boldsymbol{1} - \boldsymbol{B}(\boldsymbol{\Sigma}')\big),
\qquad
\dot\varphi = \boldsymbol{B}(\boldsymbol{\Sigma}'):\dot{\boldsymbol{E}} + \frac{\dot p}{M(\boldsymbol{\Sigma}')},
```

``\varphi`` being the change of fluid content. The first equation is
``\dot{\boldsymbol{\Sigma}} = \mathbb{C}^{\mathrm{hom}}:\dot{\boldsymbol{E}} - \dot p\,\boldsymbol{B}``
rewritten for the effective stress. The moduli depend on the state only through
the open densities, hence through the normal effective tractions.

The law is hypoelastic: the moduli are tangent moduli, and in general they are
not the second derivatives of a potential. The crack compliance mixes normal and
shear parts, while the closure depends on the normal traction only. The
response is therefore obtained by integrating the rates along the loading path,
not by a formula of the current state.

## The law in `MaterialLaws`

[`ClosingCrackPoroelasticity`](@ref) builds a [`ResidualLaw`](@ref) with two
gradients, the strain and the pore pressure, and their two fluxes, the stress and
the fluid content. Its internal variables are the effective stress
``\boldsymbol{\Sigma}'`` and the fluid content ``\varphi``. A step integrates the
rates by the backward Euler scheme, with the moduli at the end of the step:

```math
\begin{aligned}
\boldsymbol{\Sigma}' - \boldsymbol{\Sigma}'_n &= \mathbb{C}^{\mathrm{hom}}(\boldsymbol{\Sigma}'):\Delta\boldsymbol{E} + \Delta p\,\big(\boldsymbol{1} - \boldsymbol{B}(\boldsymbol{\Sigma}')\big),\\
\varphi - \varphi_n &= \boldsymbol{B}(\boldsymbol{\Sigma}'):\Delta\boldsymbol{E} + \frac{\Delta p}{M(\boldsymbol{\Sigma}')}.
\end{aligned}
```

The stress is ``\boldsymbol{\Sigma} = \boldsymbol{\Sigma}' - p\,\boldsymbol{1}``. The
scheme is first order: halving the steps halves the error. The consistent tangent
follows from the implicit-function theorem and contains the variation of the
moduli with the effective stress during the step; every block of it, between the
strain and the pressure, the stress and the fluid content, is computed.

## Scope

| | |
|:--|:--|
| families | oriented, each seeing one normal traction; a family symmetrized over all orientations is refused, since its cracks see different tractions (several oriented families sample the orientations instead) |
| closure | any open fraction ``f(\sigma_n)``, one per family; closed cracks are welded (no sliding, no friction, no hysteresis) |
| fluid | incompressible, as in the fractured-rock material; the porosity ``\phi`` is held at its given value while the cracks close |
| not covered | the permeability of the cracks; the opening of the cracks beyond their initial aperture under tension |

## [Example: a cracked rock under confinement](@id ml-ex-closing-cracks)

This example runs the [nonlinear poroelastic law of a cracked rock](@ref ml-theory-closing-cracks):
a rock whose microcracks close as it is confined, so that its stiffness rises and
its Biot coefficient falls. It then shows the two roles of the pore pressure,
which reopens the cracks through the Terzaghi effective stress but deforms the
rock through the Biot one.

### The rock

A solid of bulk modulus 40 GPa and shear modulus 25 GPa holds three families of
microcracks, normal to the three axes, each of density 0.1. Three orthogonal
families are the simplest sampling of the orientations that keeps the rock
symmetric under a hydrostatic loading. Their closure stresses are distributed
exponentially, with a mean of 20 MPa.

````@example ml_closing_cracks
using MeanFieldHomogenization, TensND, Plots
using StaticArrays: SMatrix

C_s = TensISO{3}(3 * 40.0e3, 2 * 25.0e3)                                  # MPa
rve = RVE()
add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
add_phase!(rve, :F3, PennyCrack(1.0), Dict(:C => C_s); density = 0.1)                          # normal e₃
add_phase!(rve, :F1, PennyCrack(1.0; euler_angles = (π / 2, 0.0)), Dict(:C => C_s); density = 0.1)      # normal e₁
add_phase!(rve, :F2, PennyCrack(1.0; euler_angles = (π / 2, π / 2)), Dict(:C => C_s); density = 0.1)    # normal e₂
rock = ClosingCrackPoroelasticity(rve; closure = ExponentialClosure(20.0), porosity = 0.005)
nothing #hide
````

| code | theory |
|:--|:--|
| `rve` | the solid and its crack families, at their densities with every crack open |
| `closure` | the open fraction ``f(\sigma_n)`` of a family under the normal effective traction |
| `porosity` | the porosity ``\phi`` occupied by the fluid, which sets the Biot modulus |

### Drained confinement

The rock is confined to 80 MPa with the pore pressure held at zero, so that the
effective stress is the total stress:

````@example ml_closing_cracks
P_max = 80.0
confine = LoadingPath(
    range(0, 1; length = 41); σ11 = t -> -P_max * t, σ22 = t -> -P_max * t,
    σ33 = t -> -P_max * t, σ23 = 0, σ13 = 0, σ12 = 0, p = 0
)
r = point_response(rock, confine)
nothing #hide
````

The moduli at each state are read on the consistent tangent of a step that does
not move. Its blocks are the drained stiffness ``\mathbb{C}^{\mathrm{hom}}`` and
the Biot tensor ``\boldsymbol{B}``. Their isotropic parts give the drained bulk
modulus ``K`` and the Biot coefficient ``b``:

````@example ml_closing_cracks
function moduli(law, state)
    _, 𝕂, _ = point_update(law, state.g, state, 1.0)
    K = sum(𝕂[1:3, 1:3]) / 9                  # (1 : C : 1) / 9
    b = sum(𝕂[7, 1:3]) / 3                    # (1 : B) / 3
    return K, b
end
P = -r[:σ11]
Kb = [moduli(rock, st) for st in r.states]
p1 = plot(
    P, first.(Kb) / 1.0e3; lw = 2, label = "", xlabel = "confining pressure (MPa)",
    ylabel = "drained bulk modulus K (GPa)"
)
hline!(p1, [40.0]; ls = :dash, label = "solid without cracks")
p2 = plot(P, last.(Kb); lw = 2, label = "", xlabel = "confining pressure (MPa)", ylabel = "Biot coefficient b")
plot(p1, p2; layout = (1, 2), size = (760, 320), left_margin = 3Plots.mm, bottom_margin = 4Plots.mm)
````

At zero confinement every crack is open: the rock has the linear moduli of the
cracked solid. As the confinement grows the cracks close, the bulk modulus rises
toward that of the solid and the Biot coefficient falls. The rise is fastest at
low pressure, where the thinnest cracks close.

### The pore pressure reopens the cracks

Starting from the confined state, the total stress is now held at 80 MPa and the
pore pressure raised to 60 MPa. The effective stress falls to 20 MPa, and the
cracks that the confinement had closed reopen:

````@example ml_closing_cracks
times = vcat(range(0, 1; length = 41), range(1.025, 2; length = 40))
both = LoadingPath(
    times; σ11 = t -> -P_max * min(t, 1), σ22 = t -> -P_max * min(t, 1),
    σ33 = t -> -P_max * min(t, 1), σ23 = 0, σ13 = 0, σ12 = 0, p = t -> 60.0 * max(t - 1, 0)
)
r2 = point_response(rock, both)
reopen = 41:length(r2.t)
K2 = [moduli(rock, st)[1] for st in r2.states[reopen]]
p1 = plot(
    P, first.(Kb) / 1.0e3; lw = 2, label = "drained confinement",
    xlabel = "effective pressure −Σ′ (MPa)", ylabel = "drained bulk modulus K (GPa)", legend = :bottomright
)
plot!(p1, -r2[:Σ′11][reopen], K2 / 1.0e3; lw = 2, ls = :dash, label = "pore pressure raised")
p2 = plot(
    P, 3 * r[:ε11] * 1.0e3; lw = 2, label = "drained confinement",
    xlabel = "effective pressure −Σ′ (MPa)", ylabel = "volume change (‰)", legend = :bottomleft
)
plot!(p2, -r2[:Σ′11][reopen], 3 * r2[:ε11][reopen] * 1.0e3; lw = 2, ls = :dash, label = "pore pressure raised")
plot(p1, p2; layout = (1, 2), size = (760, 320), left_margin = 3Plots.mm, bottom_margin = 4Plots.mm)
````

The two plots tell the two principles of the [theory](@ref ml-theory-closing-cracks)
apart. The moduli are the same along both paths at the same effective
pressure: the open cracks, hence the stiffness and the Biot tensor, depend on
the Terzaghi effective stress alone. The deformation is not: raising the pore
pressure recovers only part of the volume that the confinement took. The strain
rate is ``\mathbb{S}^{\mathrm{hom}}:(\dot{\boldsymbol{\Sigma}} + \boldsymbol{B}\,\dot p)``,
and while most cracks are closed the Biot coefficient is small, so that the
pore pressure acts on the deformation far less than on the cracks.

### What a wave sees

A wave samples the tangent stiffness of the state it crosses. Along an
elastic wave of the [TensND waves](@extref TensND man-plane-waves), the drained
stiffness gives the velocities of the dry rock, and the undrained one, with
the bulk modulus of the fluid in the Biot modulus (Gassmann's relation of
[Levin's theorem](@ref th-levin), §5), those of the rock saturated with water at
low frequency. The density is not part of this law: the plots show the wave
moduli ``\rho V^2``, the eigenvalues of the acoustic tensor.

````@example ml_closing_cracks
function wave_moduli(law, state, n; k_f = nothing)
    _, 𝕂, _ = point_update(law, state.g, state, 1.0)
    C = TensND.from_mandel(SMatrix{6, 6}(𝕂[1:6, 1:6]))
    k_f === nothing && return plane_waves(C, 1.0, n).velocity .^ 2
    par = poroelastic_parameters(C, C_s, 0.005; k_f)
    return plane_waves(undrained_stiffness(C, par.B, par.modulus), 1.0, n).velocity .^ 2
end
e₁, e₃ = [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]
dry = [wave_moduli(rock, st, e₃) for st in r.states]
wet = [wave_moduli(rock, st, e₃; k_f = 2.2e3) for st in r.states]       # water, MPa
p1 = plot(
    P, getindex.(dry, 1) / 1.0e3; lw = 2, label = "P, dry", xlabel = "confining pressure (MPa)",
    ylabel = "ρV² (GPa)", legend = :right
)
plot!(p1, P, getindex.(wet, 1) / 1.0e3; lw = 2, ls = :dash, label = "P, saturated")
plot!(p1, P, getindex.(dry, 2) / 1.0e3; lw = 2, label = "S, dry")
plot!(p1, P, getindex.(wet, 2) / 1.0e3; lw = 2, ls = :dash, label = "S, saturated")
hline!(p1, [40.0 + 4 * 25.0 / 3, 25.0]; ls = :dot, color = :gray, label = "solid without cracks")
````

The three families of cracks keep the rock isotropic under a hydrostatic
loading. The fluid stiffens the P wave of the cracked rock, not the S wave
(Gassmann's shear modulus is the drained one), and the difference vanishes as
the cracks close: at high confinement the rock has the moduli of its solid,
dry or saturated.

A deviatoric loading closes the cracks of one family before the others, and
the rock becomes anisotropic. After a confinement of 10 MPa, the axial stress
rises to 60 MPa while the lateral stress is held:

````@example ml_closing_cracks
axial = LoadingPath(
    range(0, 1; length = 41); σ11 = -10.0, σ22 = -10.0, σ33 = t -> -10.0 - 50.0 * t,
    σ23 = 0, σ13 = 0, σ12 = 0, p = 0
)
start = point_response(
    rock, LoadingPath(
        range(0, 1; length = 11); σ11 = t -> -10.0 * t, σ22 = t -> -10.0 * t,
        σ33 = t -> -10.0 * t, σ23 = 0, σ13 = 0, σ12 = 0, p = 0
    )
)
r3 = point_response(rock, axial; state = last(start.states))
S₃ = -r3[:σ33]
along = [wave_moduli(rock, st, e₃) for st in r3.states]
across = [wave_moduli(rock, st, e₁) for st in r3.states]
p2 = plot(
    S₃, getindex.(along, 1) / 1.0e3; lw = 2, label = "P along the load", xlabel = "axial stress (MPa)",
    ylabel = "ρV² (GPa)", legend = :right
)
plot!(p2, S₃, getindex.(across, 1) / 1.0e3; lw = 2, label = "P across the load")
plot!(p2, S₃, getindex.(across, 2) / 1.0e3; lw = 2, ls = :dash, label = "S across, fast")
plot!(p2, S₃, getindex.(across, 3) / 1.0e3; lw = 2, ls = :dash, label = "S across, slow")
plot(p1, p2; layout = (1, 2), size = (820, 340), left_margin = 3Plots.mm, bottom_margin = 4Plots.mm)
````

The cracks normal to the load close first: the P wave along the load stiffens
faster than across it, and the S wave that crosses the load splits, the one
polarized along the load being faster. This is the anisotropy induced by a
stress through the closure of cracks; that of an intact solid, by the
nonlinearity of its elasticity, is the subject of the
[third-order elasticity of TensND](@extref TensND th-third-order).

### Checks

**Every crack open: the linear cracked rock.** Under a dilation no crack
closes, and the law gives the moduli of the fractured-rock material
[`FracturedPoroelasticRock`](@ref) with every family open:

````@example ml_closing_cracks
fr = FracturedPoroelasticRock(rve, MoriTanaka(); ω₀ = (1.0e-3, 1.0e-3, 1.0e-3), porosity_ref = 0.005)
g = (ε = Mandel{Float64}(1.0e-4, 1.0e-4, 1.0e-4, 0, 0, 0), p = 0.0)
a = material_response(rock, g, initial_state(rock), 1.0).tangents.φp
b = material_response(fr, (ε = TensND.from_mandel(g.ε), p = g.p), initial_state(fr), 1.0).tangents.φp
a ≈ b
````

**The tangent is consistent**, every block of it:

````@example ml_closing_cracks
check_material_interface(rock; verbose = false)
````

### Going further

- Families symmetrized over all orientations are refused, since their cracks do
  not see one normal traction. More oriented families sample the orientations
  more finely.
- Each family may close in its own way: `closure = (F1 = …, F2 = …, F3 = …)`,
  or any function of the normal traction.
- [`acoustoelastic_coefficients`](@ref MeanFieldHomogenization.MaterialLaws.TensND.acoustoelastic_coefficients(::MeanFieldHomogenization.MaterialLaws.ClosingCrackLaw, ::MeanFieldHomogenization.MaterialLaws.TensND.AbstractTens{2, 3}))
  differentiates the wave moduli of the law with respect to a uniaxial stress:
  the [anisotropy induced by a stress](@ref app-stress-induced-anisotropy).
- The law has two fields and runs in a coupled finite-element computation as the
  poroelastic laws of the [finite-element coupling](@ref fe-quickstart) do.

## Where to go next

Next in this chapter: [The strength of a porous plastic solid](@ref ml-theory-strength) — the rigid–plastic limit of the secant method, a strength domain from a phase law, normality.

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

