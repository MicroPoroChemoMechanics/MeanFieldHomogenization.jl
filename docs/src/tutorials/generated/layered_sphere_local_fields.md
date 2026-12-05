```@meta
EditURL = "../../../../scripts/31_local_nlayers.jl"
```

# [n-layer sphere: pointwise fields](@id tut-layered-sphere-local-fields)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/31_local_nlayers.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/31_local_nlayers.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/31_local_nlayers.jl`, runs it end to end.

!!! info "Before this page"
    The tutorial [n-layer sphere: volume-averaged concentration tensors](@ref tut-layered-sphere),
    whose layer averages the pointwise fields must reproduce, and the section
    [Pointwise fields](@ref th-layered-sphere-pointwise) of the theory page on
    the layered sphere, where the fields evaluated below are written out.

The strain, stress and displacement **at a point** inside — and outside —
an n-layer composite sphere, under an arbitrary remote loading, with
perfect or imperfect interfaces.

Where [`layer_gradient_average`](@ref) gives one tensor per layer, the
pointwise API gives the field itself:

- [`LayeredSphereFields`](@ref)`(sphere, C₀)` — solve the recurrence once;
- [`local_gradient_gradient_concentration`](@ref)`(sol, x)` — ``\mathbb{A}(\underline x)`` with
  ``\boldsymbol\varepsilon(\underline x) = \mathbb{A}(\underline x):\boldsymbol\varepsilon^\infty``, and its three
  siblings `local_flux_gradient_concentration`, `local_gradient_flux_concentration`,
  `local_flux_flux_concentration` for a remote stress;
- [`local_gradient`](@ref), [`local_flux`](@ref),
  [`local_displacement`](@ref) — the fields for one loading;
- [`layer_index`](@ref)`(sphere, r; side)` — which region a radius belongs
  to, and which limit is meant exactly on an interface.

``\mathbb{A}(\underline x)`` is transversely isotropic about ``\underline n = \underline x/r``
and carries no major symmetry, so it is a `TensTI{4,T,6}`: six Walpole
scalars and an axis, not an 81-component array.

````@example layered_sphere_local_fields
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using Printf
using Plots
gr();

default(; left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
````

## Setup — a stiff core in a compliant ITZ shell

The classic three-phase model of a cement paste: a stiff aggregate, a
compliant interfacial transition zone, and the matrix at infinity.

````@example layered_sphere_local_fields
_stiff_Enu(E, ν) = TensISO{3}(3E / (3 * (1 - 2ν)), 2E / (2 * (1 + ν)))

const C₀ = _stiff_Enu(30.0, 0.3)      # matrix
const Cᵢ = _stiff_Enu(100.0, 0.2)     # core (aggregate)
const Cₛ = _stiff_Enu(10.0, 0.35)      # ITZ shell

const R = 1.0                          # core radius
const Rₛ = 1.5                         # shell outer radius

const sphere = LayeredSphere((R, Rₛ), (Cᵢ, Cₛ))
const sol = LayeredSphereFields(sphere, C₀)
````

## Radial profiles under a hydrostatic far field

``\boldsymbol\varepsilon^\infty = \varepsilon_v\,\boldsymbol 1``. The displacement is
purely radial, ``u_r = A_k r + B_k/r^2``, so ``\sigma_{rr}`` is continuous
across every perfect interface while ``\sigma_{\theta\theta}`` jumps with
the modulus.

````@example layered_sphere_local_fields
const εᵥ = 1.0
const ε∞_hyd = εᵥ * TensISO{3}(1.0)

"Radial and hoop stress at radius `r` under the remote loading `ε∞`."
function radial_hoop(sol, r, ε∞; side = :outer)
    σ = local_flux(sol, [r, 0.0, 0.0], ε∞; side)
    return σ[1, 1], σ[2, 2]              # e₁ is radial here, e₂ is a hoop axis
end

rs = range(1.0e-6, 4 * Rₛ; length = 600)
σrr_h = [radial_hoop(sol, r, ε∞_hyd)[1] for r in rs]
σθθ_h = [radial_hoop(sol, r, ε∞_hyd)[2] for r in rs]

σ_far = 3 * (30.0 / (3 * (1 - 2 * 0.3))) * εᵥ   # 3K₀ εᵥ

println("Hydrostatic far field, σ∞ᵢᵢ = 3K₀εᵥ = ", round(σ_far; digits = 4))
@printf "  %-9s  %12s  %12s\n" "r" "σ_rr" "σ_θθ"
for r in (0.5R, R, 0.5(R + Rₛ), Rₛ, 2Rₛ)
    σrr, σθθ = radial_hoop(sol, r, ε∞_hyd)
    @printf "  %-9.4f  %+12.6f  %+12.6f\n" r σrr σθθ
end
````

Continuity of the radial traction is a property of the solution, not
something imposed on the plot — `side = :inner` and `side = :outer` are
the two limits at an interface radius.

````@example layered_sphere_local_fields
for r in (R, Rₛ)
    Δ = abs(
        radial_hoop(sol, r, ε∞_hyd; side = :outer)[1] -
            radial_hoop(sol, r, ε∞_hyd; side = :inner)[1]
    )
    @printf "  σ_rr continuity at r = %.2f :  Δ = %.3e\n" r Δ
end
````

## Radial profiles under a deviatoric far field

The deviatoric (``Y_2``) part is what the averaged API could not reach.
Under a uniaxial ``\boldsymbol\varepsilon^\infty = \underline e_3\otimes\underline e_3`` the field is
no longer radial: it depends on ``\theta`` as well, and both the radial
and hoop stresses vary along the interface.

````@example layered_sphere_local_fields
const ε∞_uni = Tens(diagm([0.0, 0.0, 1.0]))
````

Note the two spellings of a point: a Cartesian vector, as here, or the three
separate arguments `(r, θ, φ)`.  `local_flux(sol, a, b, c, ε∞)` is the
SPHERICAL form — passing Cartesian components that way silently evaluates
somewhere else entirely.

````@example layered_sphere_local_fields
"σ in the meridian plane φ = 0, at colatitude θ, in the canonical basis."
σ_at(sol, r, θ, ε∞; side = :outer) =
    local_flux(sol, [r * sin(θ), 0.0, r * cos(θ)], ε∞; side)

σzz_pole = [σ_at(sol, r, 0.0, ε∞_uni)[3, 3] for r in rs]      # along the load axis
σzz_eq = [σ_at(sol, r, π / 2, ε∞_uni)[3, 3] for r in rs]      # perpendicular to it
````

## A spring interface debonds the core

`SpringInterface(kn, kt)` takes the interface **stiffnesses**; the softer
the interface, the larger the displacement jump it allows. The traction
stays continuous.

````@example layered_sphere_local_fields
const sphere_spring = LayeredSphere(
    (R, Rₛ), (Cᵢ, Cₛ);
    interfaces = (SpringInterface(20.0, 12.0), PerfectInterface{Float64}())
)
const sol_spring = LayeredSphereFields(sphere_spring, C₀)

let n = [1.0, 0.0, 0.0], x = R * n
    u⁻ = local_displacement(sol_spring, x, ε∞_hyd; side = :inner)
    u⁺ = local_displacement(sol_spring, x, ε∞_hyd; side = :outer)
    t = local_flux(sol_spring, x, ε∞_hyd; side = :inner)[1, 1]
    @printf "\nSpring interface at r = R:  [u_r] = %.6f,  σ_rr/kn = %.6f\n" (u⁺[1] - u⁻[1]) (t / 20.0)
end

σrr_s = [radial_hoop(sol_spring, r, ε∞_hyd)[1] for r in rs]
σθθ_s = [radial_hoop(sol_spring, r, ε∞_hyd)[2] for r in rs]
````

## Figure 1 — radial stress profiles

Left: hydrostatic loading, perfect interfaces. Middle: the same with a
spring interface at the core boundary. Right: the deviatoric response,
along and across the loading axis.

````@example layered_sphere_local_fields
p1 = plot(;
    xlabel = "r", ylabel = "σ / (3K₀εᵥ)", legend = :bottomright, grid = true,
    title = "hydrostatic, perfect interfaces"
)
plot!(p1, rs, σrr_h ./ σ_far; lw = 2, color = :crimson, label = "σ_rr")
plot!(p1, rs, σθθ_h ./ σ_far; lw = 2, color = :navy, label = "σ_θθ")
hline!(p1, [1.0]; lw = 1, ls = :dot, color = :black, label = "σ∞")
vline!(p1, [R, Rₛ]; lw = 1, ls = :dash, color = :grey, label = "")

p2 = plot(;
    xlabel = "r", ylabel = "σ / (3K₀εᵥ)", legend = :bottomright, grid = true,
    title = "hydrostatic, spring at r = R"
)
plot!(p2, rs, σrr_s ./ σ_far; lw = 2, color = :crimson, label = "σ_rr")
plot!(p2, rs, σθθ_s ./ σ_far; lw = 2, color = :navy, label = "σ_θθ")
hline!(p2, [1.0]; lw = 1, ls = :dot, color = :black, label = "σ∞")
vline!(p2, [R, Rₛ]; lw = 1, ls = :dash, color = :grey, label = "")

p3 = plot(;
    xlabel = "r", ylabel = "σ_zz", legend = :bottomright, grid = true,
    title = "deviatoric ε∞ = diag(0,0,1)"
)
plot!(p3, rs, σzz_pole; lw = 2, color = :darkorange, label = "θ = 0 (pole)")
plot!(p3, rs, σzz_eq; lw = 2, color = :seagreen, label = "θ = π/2 (equator)")
vline!(p3, [R, Rₛ]; lw = 1, ls = :dash, color = :grey, label = "")

fig1 = plot(
    p1, p2, p3; layout = (1, 3), size = (1500, 460),
    left_margin = 8Plots.mm, bottom_margin = 8Plots.mm,
    plot_title = "Pointwise stress in a two-layer sphere"
)
````

## Figure 2 — a meridian map of the norm of the stress deviator

The deviatoric part of the uniaxial loading breaks the spherical symmetry,
so the field is two-dimensional. A meridian slice ``(x, z)`` of
``\sigma_d = \sqrt{\boldsymbol\sigma^d:\boldsymbol\sigma^d}``, with no factor (see
[Conventions](@ref th-notation-deviatoric)), shows the ITZ concentrating the
shear and the core shielding.

````@example layered_sphere_local_fields
"Norm of the stress deviator, `σ_d = √(σᵈ:σᵈ)`."
deviatoric_norm(σ) = norm(σ - (tr(σ) / 3) * TensISO{3}(1.0))

xs = range(-2.6Rₛ, 2.6Rₛ; length = 220)
zs = range(-2.6Rₛ, 2.6Rₛ; length = 220)
σd_map = [
    let r = hypot(x, z)
        r < 1.0e-9 ? deviatoric_norm(local_flux(sol, [0.0, 0.0, 0.0], ε∞_uni)) :
            deviatoric_norm(local_flux(sol, [x, 0.0, z], ε∞_uni))
    end
        for z in zs, x in xs
]

fig2 = heatmap(
    xs, zs, σd_map;
    aspect_ratio = 1, c = :viridis, xlabel = "x", ylabel = "z",
    title = "σ_d = √(σᵈ:σᵈ), ε∞ = e₃⊗e₃",
    size = (620, 560), right_margin = 6Plots.mm
)
let θ = range(0, 2π; length = 400)
    plot!(fig2, R .* cos.(θ), R .* sin.(θ); lw = 1.5, color = :white, label = "")
    plot!(fig2, Rₛ .* cos.(θ), Rₛ .* sin.(θ); lw = 1.5, color = :white, ls = :dash, label = "")
end
````

## The pointwise field reproduces the layer averages

Averaging ``\mathbb{A}(\underline x)`` over a layer must return the
``(\alpha_k, \beta_k)`` the averaged API reports —
[`shell_concentration`](@ref) exposes that identity from the same cached
amplitudes, so the two approaches cannot drift apart.

````@example layered_sphere_local_fields
println("\nlayer   α_k (pointwise)   α_k (averaged)   β_k (pointwise)   β_k (averaged)")
for k in 1:layer_count(sphere)
    αp, βp = shell_concentration(sol, k)
    A = gradient_gradient_concentration(sphere, C₀; layer = k)
    αa, βa = TensND.coefficients(A)
    @printf "  %d      %14.10f   %14.10f   %14.10f   %14.10f\n" k αp αa βp βa
end
````

The pointwise and averaged columns coincide layer by layer, both being read
from the same amplitudes of the recurrence.

## Where to go next

A sphere keeps every layer concentric and every field a function of the radius
and of one angle. [The n-layer confocal spheroid: geometry and effective conductivity](@ref tut-layered-spheroid-effective)
gives up that symmetry for a nest of confocal spheroids, treated first in
conduction, where the equivalent particle comes out of a harmonic series. The
core, shell and matrix used above form the three-phase model of an aggregate
and its interfacial transition zone, whose effect on the stiffness of a
concrete is measured in
[The interfacial transition zone in concrete](@ref app-itz-concrete).

Next in this chapter: [Layered sphere: modes and transfer matrices, symbolically](@ref tut-layered-sphere-symbolic) — the modes of a layer, what an interface transmits and the chaining of the layers, derived with symbols; two closed forms.

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

