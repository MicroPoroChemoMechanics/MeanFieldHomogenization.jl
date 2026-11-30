```@meta
EditURL = "../../../../scripts/112_aging_layered_spheroid.jl"
```

# [An aging layered spheroid, checked three ways](@id tut-aging-layered-spheroid)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/112_aging_layered_spheroid.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/112_aging_layered_spheroid.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/112_aging_layered_spheroid.jl`, runs it end to end.

!!! info "Before this page"
    The theory of [The confocal layered spheroid](@ref th-visco-layered-spheroid)
    in aging viscoelasticity, built on
    [Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv),
    and the tutorial [A creeping laminate](@ref tut-laminate-alv) for the
    Volterra matrices of a computation.

A confocal spheroid made of aging layers has a concentration kernel computed
from the elastic solution of the spheroid, with the Poisson kernel of each layer
in place of its Poisson ratio. This page compares it with three independent
approaches: the elastic spheroid when nothing ages, the Eshelby solution of a
homogeneous spheroid in an aging matrix, and, for laws that do not age, the
correspondence principle with a numerical inversion of the Laplace–Carson
transform. It ends with what aging changes.

````@example aging_layered_spheroid
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using Printf
using Plots

default(; left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
````

## The spheroid and the laws

A [`LayeredSpheroid`](@ref MeanFieldHomogenization.LayeredSpheroids.LayeredSpheroid)
takes the semi-axes of its layers along its axis and across it; confocal
layers share ``a^2-b^2``. Here a prolate core of semi-axes ``(1, 0.6)`` and a
coating of axial semi-axis ``1.3``:

````@example aging_layered_spheroid
b₂ = sqrt(1.3^2 - (1.0^2 - 0.6^2))
geometry(laws) = LayeredSpheroid((1.0, 1.3), (0.6, b₂), laws)
nothing #hide
````

A relaxation law of the aging viscoelastic module is any function of the
current time ``t`` and of the time of loading ``t'``. Each modulus here relaxes
toward a long-term value with a characteristic time that grows with the age
at loading:

````@example aging_layered_spheroid
aging(k₀, k₁, τk, m₀, m₁, τm) = ViscoLaw(
    (t, t′) -> TensISO{3}(3 * (k₀ + k₁ * exp(-(t - t′) / (τk + t′ / 2))), 2 * (m₀ + m₁ * exp(-(t - t′) / (τm + t′))))
)
law_M = aging(2.0, 1.5, 1.0, 0.7, 0.6, 0.8)          # the matrix
law_core = aging(4.0, 2.0, 0.5, 1.5, 1.2, 2.0)       # the core
law_coat = aging(1.0, 0.5, 2.0, 0.4, 0.8, 0.3)       # the coating
nothing #hide
````

The concentration kernel of the whole spheroid, or of one layer, is a
``6n\times 6n`` Volterra matrix on the instants of `times`:

````@example aging_layered_spheroid
times = collect(range(0.0, 4.0; length = 17))
A = gradient_gradient_concentration_alv(geometry((law_core, law_coat)), law_M, times)
size(A)
````

## Nothing ages: the elastic spheroid at every instant

With elastic layers and an elastic matrix, the kernel is the elastic
concentration tensor at every instant, the identity of the Volterra algebra
times the elastic tensor:

````@example aging_layered_spheroid
C₀, C₁, C₂ = TensISO{3}(6.0, 1.4), TensISO{3}(9.0, 2.0), TensISO{3}(15.0, 4.0)
elastic = geometry((C₁, C₂))
few = [0.0, 1.0, 2.5]
A_el = MeanFieldHomogenization.LayeredSpheroids.spheroid_strain_concentration(elastic, C₀).A
maximum(abs, gradient_gradient_concentration_alv(elastic, heaviside_law(C₀), few) - kron(I(3), TensND.mandel(A_el)))
````

## One aging layer: the classical Eshelby solution

A spheroid of a single layer is a homogeneous spheroid. Its kernel in an aging
matrix follows from the Hill kernel of the spheroid,
[`hill_kernel`](@ref), and the dilute concentration
``(H\,\mathbb I+\mathbb P\circ\Delta\mathbb C)^{-1^\circ}`` of
[`dilute_concentration_alv`](@ref), with no Papkovich–Neuber potential. The
two approaches agree for a prolate and for an oblate spheroid:

````@example aging_layered_spheroid
matrix_of(law) = Matrix(VolterraOperator(law, TimeGrid(times)))
eshelby(a, b) = dilute_concentration_alv(matrix_of(law_core), matrix_of(law_M), hill_kernel(Ellipsoid(b, b, a), law_M, times))
[maximum(abs, gradient_gradient_concentration_alv(LayeredSpheroid((a,), (b,), (law_core,)), law_M, times) - eshelby(a, b))
    for (a, b) in ((1.0, 0.6), (0.6, 1.0))]
````

A coating of the matrix itself leaves the core with the dilute concentration
of its own shape:

````@example aging_layered_spheroid
coated = geometry((law_core, law_M))
maximum(abs, gradient_gradient_concentration_alv(coated, law_M, times; layer = 1) - eshelby(1.0, 0.6))
````

## Laws that do not age: the correspondence principle

When every law depends on ``t-t'`` alone, the Laplace–Carson transform turns
the problem into an elastic one: the concentration is the elastic
concentration with the transformed moduli ``k^*(p)``, ``\mu^*(p)``, and its
inverse transform is the response to a unit strain applied at ``t=0``. For
``k(t)=k_0+k_1\,\mathrm e^{-t/\tau}``, ``k^*(p)=k_0+k_1\,p/(p+1/\tau)``. The
inversion of [`GaverStehfest`](@ref) uses real values of ``p`` only, which the
elastic solver needs:

````@example aging_layered_spheroid
nonaging(k₀, k₁, τk, m₀, m₁, τm) = (
    ViscoLaw((t, t′) -> TensISO{3}(3 * (k₀ + k₁ * exp(-(t - t′) / τk)), 2 * (m₀ + m₁ * exp(-(t - t′) / τm)))),
    p -> TensISO{3}(3 * (k₀ + k₁ * p / (p + 1 / τk)), 2 * (m₀ + m₁ * p / (p + 1 / τm))),
)
(lawM_na, carson_M), (law1_na, carson_1), (law2_na, carson_2) =
    nonaging(2.0, 1.5, 1.0, 0.7, 0.6, 0.8), nonaging(4.0, 2.0, 0.5, 1.5, 1.2, 2.0), nonaging(1.0, 0.5, 2.0, 0.4, 0.8, 0.3)
A_carson(p) = Matrix(TensND.mandel(
    MeanFieldHomogenization.LayeredSpheroids.spheroid_strain_concentration(geometry((carson_1(p), carson_2(p))), carson_M(p)).A
))
checked = [1.0, 2.0, 4.0]
A_lc = [inverse_carson(A_carson, t, GaverStehfest(16)) for t in checked]
nothing #hide
````

The Volterra matrix applied to a constant history gives the same response,
its block at the instant ``t``:

````@example aging_layered_spheroid
function step_response(n)
    grid = collect(range(0.0, 4.0; length = n))
    Ah = gradient_gradient_concentration_alv(geometry((law1_na, law2_na)), lawM_na, grid)
    step = Ah * kron(ones(n), I(6))                # a unit history from t = 0
    return [step[(6i - 5):(6i), :] for i in (findfirst(≈(t), grid) for t in checked)]
end
ns = [9, 17, 33, 65]
gaps = [maximum(maximum(abs, s - l) for (s, l) in zip(step_response(n), A_lc)) for n in ns]
for (n, g) in zip(ns, gaps)
    @printf "n = %3d   max |aging solver − Laplace–Carson| = %.2e\n" n g
end
````

Halving the step divides the gap by four: the aging solver converges at the
order two of its trapezoidal rule to the solution of the correspondence
principle, whose own error, that of the inversion, is far below.

````@example aging_layered_spheroid
plot(4.0 ./ (ns .- 1), gaps; xscale = :log10, yscale = :log10, marker = :circle, label = "aging solver − Laplace–Carson",
    xlabel = "time step", ylabel = "largest difference", legend = :topleft)
plot!(4.0 ./ (ns .- 1), gaps[end] .* ((ns[end] - 1) ./ (ns .- 1)) .^ 2; ls = :dash, label = "slope 2")
````

## What aging changes

The kernel ``\mathbb A(t,t')`` of the aging spheroid depends on the age
``t'`` at which the strain is applied. Its axial component, for strains
applied at three ages, against the same layers without aging:

````@example aging_layered_spheroid
function axial_after(Ah, grid, i₀)
    rows = [Ah[(6i - 5):(6i), :] for i in eachindex(grid)]
    return [sum(rows[i][3, (6j - 5):(6j)][3] for j in i₀:i) for i in i₀:length(grid)]   # unit step from t_{i₀}
end
grid = collect(range(0.0, 4.0; length = 33))
A_ag = gradient_gradient_concentration_alv(geometry((law_core, law_coat)), law_M, grid)
A_na = gradient_gradient_concentration_alv(geometry((law1_na, law2_na)), lawM_na, grid)
p = plot(; xlabel = "time t − t′", ylabel = "𝔸₃₃₃₃(t, t′)", legend = :bottomright)
for (i₀, c) in ((1, 1), (9, 2), (17, 3))
    plot!(p, grid[i₀:end] .- grid[i₀], axial_after(A_ag, grid, i₀); color = c, label = @sprintf("aging, t′ = %.1f", grid[i₀]))
end
plot!(p, grid .- grid[1], axial_after(A_na, grid, 1); color = :black, ls = :dash, label = "without aging")
p
````

Without aging every curve would be the dashed one, shifted to its age. With
aging, the later the strain is applied, the more slowly the response evolves:
the characteristic times of the layers grow with their age.

## Where to go next

The calls are those of
[Viscoelastic homogenization](@ref man-visco-layered-spheroid). The
derivatives used throughout these tutorials have their own group, from
[Derivatives and sensitivities](@ref tut-sensitivities); the Volterra assembly
is differentiated in
[Derivatives through the aging-viscoelastic calculation](@ref tut-alv-sensitivities).

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

