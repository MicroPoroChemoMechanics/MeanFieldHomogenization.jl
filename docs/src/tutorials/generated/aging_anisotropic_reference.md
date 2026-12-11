```@meta
EditURL = "../../../../scripts/115_aging_anisotropic_reference.jl"
```

# [Aligned spheroids in an aging matrix: an anisotropic reference](@id tut-aging-anisotropic-reference)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/115_aging_anisotropic_reference.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/115_aging_anisotropic_reference.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/115_aging_anisotropic_reference.jl`, runs it end to end.

!!! info "Before this page"
    The theory of [the Hill kernel against an anisotropic reference](@ref th-visco-hill-aniso)
    and of its [transversely isotropic case](@ref th-visco-hill-ti), and the
    tutorial [Aging viscoelastic schemes side by side](@ref tut-alv-schemes)
    for the schemes on an isotropic reference.

Aligned spheroids make an aging composite transversely isotropic. As soon as
that composite is itself the medium in which an inclusion is embedded (the
matrix of a second scale, or the running estimate of a self-consistent
scheme), the Hill kernel has an anisotropic aging reference. This page builds
such a medium from the laws of [barthelemyIJSS2016](@citet), looks at the
Hill kernel against it, and uses it in two ways.

No published curve exists for these cases: [barthelemyIJES2019](@citet)
leaves the anisotropic aging matrix as an open question. The paper provides
the laws and the shape; each result below is checked against an independent
computation of the package, stated where it is made.

````@example aging_anisotropic_reference
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using JSON
using Plots

default(; left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
````

## The laws and the shape

[barthelemyIJSS2016](@citet), §6.2, takes for each phase a uniaxial creep
compliance made of two Kelvin chains whose amplitude decreases with the age
``t'`` at loading, and a constant Poisson ratio ``\nu``:

```math
\begin{aligned}
L_E(t,t') &= \frac{1}{E} + \mathrm{e}^{-(t'/\tau_a)^2}\sum_{i=1}^{2}s_i\,\bigl(1-\mathrm{e}^{-(t-t')/\tau_i}\bigr),
\\
\mathbb{L}(t,t') &= L_E(t,t')\,\bigl[(1-2\nu)\,\mathbb{J}+(1+\nu)\,\mathbb{K}\bigr].
\end{aligned}
```

````@example aging_anisotropic_reference
paper = JSON.parsefile(joinpath(pkgdir(MeanFieldHomogenization), "data", "literature", "barthelemyIJSS2016.json"))
value(name) = paper["quantities"][name]["value"]
function creep_law(phase)
    ν, E, s₁, s₂, τ₁, τ₂, τₐ = (value("$(q)_$phase") for q in ("nu", "E", "s1", "s2", "tau1", "tau2", "tau_a"))
    L_E(t, t′) = 1 / E + exp(-(t′ / τₐ)^2) * (s₁ * (1 - exp(-(t - t′) / τ₁)) + s₂ * (1 - exp(-(t - t′) / τ₂)))
    return ViscoLaw((t, t′) -> TensISO{3}(L_E(t, t′) * (1 - 2ν), L_E(t, t′) * (1 + ν)), :creep)
end
law_M, law_I = creep_law("matrix"), creep_law("inhomogeneity")
γ = value("aspect_ratio")
Main.show_literature("barthelemyIJSS2016") # hide
````

The time grid starts a geometric sequence of instants at each age of loading
that is looked at below, so that the short characteristic times are resolved
just after each of them:

````@example aging_anisotropic_reference
ages = [0.0, 10.0, 20.0, 40.0]
times = sort(unique(vcat(([t′ + 0.05 * 1.75^k for k in 0:13 if t′ + 0.05 * 1.75^k < 100] for t′ in ages)..., ages, 100.0)))
grid = TimeGrid(times)
length(times)
````

The laws are creep compliances; the relaxation operators the schemes take are
their Volterra inverses:

````@example aging_anisotropic_reference
R_M, R_I = inv(VolterraOperator(law_M, grid)), inv(VolterraOperator(law_I, grid))
````

## First scale: aligned oblate spheroids

Oblate spheroids of aspect ratio ``\gamma = 0.2`` and of axis
``\underline{e}_3``, all parallel, in the matrix. The Mori–Tanaka estimate has
the isotropic matrix as reference; its result is transversely isotropic:

````@example aging_anisotropic_reference
flat = Ellipsoid(1.0, 1.0, γ)
scale₁ = RVE()
add_phase!(scale₁, :M, Sphere(), Dict(:C => R_M); fraction = :rest)
add_phase!(scale₁, :I, flat, Dict(:C => R_I); fraction = 0.15)
C₁ = homogenize_alv(scale₁, MoriTanaka(:M), :C)
````

## The Hill kernel against the first scale

[`hill_kernel`](@ref) of a spheroid of axis ``\underline{e}_3`` against
``\mathbb{C}_1`` takes the mean over the polar angle alone. At two equal
instants it is the elastic Hill tensor of the instantaneous moduli, which
[`hill_tensor`](@ref) computes in closed form: an independent check of every
diagonal block.

````@example aging_anisotropic_reference
P = hill_kernel(flat, C₁, times)
block(M, p, q) = M[(6p - 5):(6p), (6q - 5):(6q)]
elastic_hill(p) = TensND.mandel(TensND.canonical_components(hill_tensor(flat, operator_value(C₁, p, p))))
maximum(norm(block(P, p, p) - elastic_hill(p)) / norm(elastic_hill(p)) for p in eachindex(times))
````

Against an anisotropic aging reference the kernel loses its major symmetry in
general ([theory](@ref th-visco-hill-aniso)). It keeps it here, as the block
between the last instant and the first shows, with that of the reference:

````@example aging_anisotropic_reference
asymmetry(M) = norm(M - M') / norm(M)
n = length(times)
(asymmetry(block(Matrix(C₁), n, 1)), asymmetry(block(P, n, 1)))
````

The reason is the constant Poisson ratio of each phase. Their relaxation
kernels are ``r_M\,\mathbb{C}_M`` and ``r_I\,\mathbb{C}_I``, with scalar
kernels ``r_M`` and ``r_I`` and constant tensors. The Hill kernel against the
matrix is ``r_M^{-1^{\circ}}`` times an elastic one, so that the concentration
kernel involves the single scalar kernel
``z = r_M^{-1^{\circ}}\circ r_I``, and the estimate reads
``\mathbb{C}_1 = r_M\circ\mathbb{G}(z)``, where the components of
``\mathbb{G}`` are functions of ``z`` alone, which commute with one another.
The acoustic tensor of ``\mathbb{C}_1`` is then ``r_M`` times a symmetric
tensor with commuting components, whose inverse is symmetric. The same holds
on the second scale and for the self-consistent estimate below: a cell of two
phases with constant Poisson ratios does not show the loss of the major
symmetry, which needs three kernels that do not commute, as in the example of
the theory page.

## Second scale: the first one as a matrix

Spheroidal pores of the same axis, ten times larger than the inclusions of
the first scale, are embedded in ``\mathbb{C}_1``. The matrix of this
Mori–Tanaka estimate is transversely isotropic and aging:

````@example aging_anisotropic_reference
void = VolterraOperator(TensISO{3}(0.0, 0.0), grid)
scale₂ = RVE()
add_phase!(scale₂, :paste, Sphere(), Dict(:C => C₁); fraction = :rest)
add_phase!(scale₂, :pores, flat, Dict(:C => void); fraction = 0.1)
C₂ = homogenize_alv(scale₂, MoriTanaka(:paste), :C)
````

At each instant the estimate is the elastic one of the instantaneous moduli,
computed here by [`homogenize`](@ref) on the two scales:

````@example aging_anisotropic_reference
function elastic_two_scales(p)
    el₁ = RVE()
    add_phase!(el₁, :M, Sphere(), Dict(:C => operator_value(R_M, p, p)); fraction = :rest)
    add_phase!(el₁, :I, flat, Dict(:C => operator_value(R_I, p, p)); fraction = 0.15)
    el₂ = RVE()
    add_phase!(el₂, :paste, Sphere(), Dict(:C => homogenize(el₁, MoriTanaka(:M), :C)); fraction = :rest)
    add_phase!(el₂, :pores, flat, Dict(:C => TensISO{3}(0.0, 0.0)); fraction = 0.1)
    return TensND.mandel(TensND.canonical_components(homogenize(el₂, MoriTanaka(:paste), :C)))
end
maximum(norm(block(Matrix(C₂), p, p) - elastic_two_scales(p)) / norm(elastic_two_scales(p)) for p in (1, n ÷ 2, n))
````

The creep kernel is the Volterra inverse of the relaxation one. Its
components along the axis and across it, for a unit stress applied at each
age, show the anisotropy and the aging of the two-scale material:

````@example aging_anisotropic_reference
J₂ = operator_law(inv(C₂))
component(J, i, t, t′) = TensND.canonical_components(J(t, t′))[i, i, i, i]
plt = plot(; xlabel = "t", ylabel = "creep compliance", legend = :outerright, size = (760, 400))
for (c, t′) in enumerate(ages)
    ts = filter(≥(t′), times)
    plot!(plt, ts, [component(J₂, 3, t, t′) for t in ts]; color = c, label = "J₃₃₃₃, t′ = $(Int(t′))")
    plot!(plt, ts, [component(J₂, 1, t, t′) for t in ts]; color = c, linestyle = :dash, label = "J₁₁₁₁, t′ = $(Int(t′))")
end
plt
````

## A self-consistent estimate with aligned grains

In a self-consistent scheme the reference of every Hill kernel is the
estimate itself. With the two phases as aligned oblate grains, the estimate
is transversely isotropic and aging, and each iteration takes the kernels
against it:

````@example aging_anisotropic_reference
aligned = RVE()
add_phase!(aligned, :M, flat, Dict(:C => R_M); fraction = :rest)
add_phase!(aligned, :I, flat, Dict(:C => R_I); fraction = 0.4)
C_sc = homogenize_alv(aligned, SelfConsistent(), :C)
````

With the same grains in all orientations (`symmetrize = :iso`) the estimate
is isotropic. The two creep compliances of the aligned material lie on either
side of it:

````@example aging_anisotropic_reference
random = RVE()
add_phase!(random, :M, flat, Dict(:C => R_M); fraction = :rest, symmetrize = :iso)
add_phase!(random, :I, flat, Dict(:C => R_I); fraction = 0.4, symmetrize = :iso)
J_sc, J_iso = operator_law(inv(C_sc)), operator_law(inv(homogenize_alv(random, SelfConsistent(), :C)))
t′ = ages[2]
ts = filter(≥(t′), times)
plot(ts, [component(J_sc, 3, t, t′) for t in ts]; label = "aligned, J₃₃₃₃", xlabel = "t", ylabel = "creep compliance, t′ = $(Int(t′))", legend = :bottomright)
plot!(ts, [component(J_sc, 1, t, t′) for t in ts]; label = "aligned, J₁₁₁₁")
plot!(ts, [component(J_iso, 1, t, t′) for t in ts]; label = "all orientations", linestyle = :dash)
````

## Where to go next

The reference media the Hill kernels accept, their cost and what still needs
an isotropic estimate are listed in
[The reference medium of the Hill kernels](@ref man-alv-iso-reference); the
derivation is in
[Anisotropic reference: the mean over the directions](@ref th-visco-hill-aniso).

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

