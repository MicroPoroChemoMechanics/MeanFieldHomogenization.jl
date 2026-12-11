# [Ellipsoidal inclusions](@id man-ellipsoidal-inclusions)

!!! info "Before this page"
    [Hill polarization tensors](@ref th-hill-tensors), where the tensor returned
    by `hill_tensor` below is derived, and, for a first reading,
    [Getting started](@ref getting-started).

The ellipsoid is the one shape for which the strain is uniform inside the
inclusion, which is what makes a Hill tensor exist at all
([The Eshelby inclusion problem](@ref th-eshelby-problem)). An
[`Ellipsoid`](@ref) is built from its semi-axes, in any order — the constructor
sorts them decreasing and permutes the local frame to match, so ``a \ge b \ge c``
always holds downstream.

```julia
using MeanFieldHomogenization, TensND
E, ν = 210e3, 0.3
λ = E*ν/((1+ν)*(1-2ν)); μ = E/(2*(1+ν))
C₀ = TensISO{3}(3*(λ+2μ/3), 2μ)

# Sphere
hill_tensor(Sphere(), C₀)

# Prolate spheroid
hill_tensor(Ellipsoid(3.0, 1.0, 1.0), C₀)

# 2D ellipse, in the plane strain of the same material
hill_tensor(Ellipsoid(1.0, 0.5), plane_strain_stiffness(C₀))
```

The two aspect ratios that recur everywhere are the in-plane ``\eta = b/a`` and
the flatness ``\omega = c/a``; both are read off the stored semi-axes:

```@example ellipsoids
using MeanFieldHomogenization
using TensND
include(joinpath(pkgdir(MeanFieldHomogenization), "scripts", "common", "docviz.jl"));
nothing # hide
```

```@example ellipsoids
ell = Ellipsoid(3.0, 1.5, 0.8)
a, b, c = ell.semi_axes
(a = a, b = b, c = c, η = b / a, ω = c / a, shape = MeanFieldHomogenization.shape_trait(ell))
```

```@example ellipsoids
plotly_scene(shape_traces(ell); uid = "man-ellipsoid", height = 440,
    title = "Ellipsoid(3.0, 1.5, 0.8) — dashed guides are the principal semi-axes")
```

Every other spheroid and the degenerate limits below are drawn side by side in
[The inclusion zoo](@ref man-inclusion-gallery).

## [The Hill tensor at a point](@id man-hill-at-a-point)

A uniform polarization ``\boldsymbol{\tau}`` of the ellipsoid creates the strain
``-\mathbb{P}(\underline{x}):\boldsymbol{\tau}`` at the point ``\underline{x}``,
inside or outside ([The Hill tensor outside an ellipsoid](@ref th-hill-exterior)).
A third argument to [`hill_tensor`](@ref) gives ``\mathbb{P}(\underline{x})``:

```julia
hill_tensor(ell, C₀, x; abstol = 1e-8, reltol = 1e-6, maxiters = 1_000_000)
```

- `x` is counted from the center of the ellipsoid, as a vector of its
  canonical components or as a TensND tensor of order 1;
- inside the ellipsoid, boundary included, the result is the uniform tensor
  `hill_tensor(ell, C₀)`; outside, it depends on the point and decays as
  ``\|\underline{x}\|^{-d}``;
- `ell` is an `Ellipsoid` of space or of the plane, `Sphere(a)` included; `C₀`
  is a stiffness (order 4) or a conductivity (order 2) of any symmetry class.

| `C₀` | outside the ellipsoid |
| :-- | :-- |
| a conductivity, any symmetry | closed form, through the confocal ellipsoid of the point |
| an isotropic stiffness, `TensISO{4}` | closed form |
| any other stiffness | integral over a band of directions, to the tolerances `abstol`, `reltol`, `maxiters` |

The keywords act on that integral only. With symbols the side of the point
cannot be decided: the point is taken outside, and only the sphere and the disc
in an isotropic matrix are written ([theory, section 5](@ref th-hill-exterior)).
The result is a dense tensor in the frame of the ellipsoid, on both sides.

```@example ellipsoids
using LinearAlgebra
C₀ = iso_stiffness_young_poisson(210.0e3, 0.3)
P(x) = hill_tensor(ell, C₀, x)
norm(P([1.0, 0.5, 0.2]) - hill_tensor(ell, C₀))         # a point inside
```

```@example ellipsoids
e₁, e₂, e₃ = (𝐞(i, 3, Float64) for i in 1:3)                # unit vectors, as numbers
x = 4e₁ + e₂ + 0.5e₃                                       # a point outside, as a tensor
norm(P(x) - P([4.0, 1.0, 0.5])) / norm(P(x))
```

```@example ellipsoids
Cti = TensTI{4}(10.0, 4.0, 3.0, 9.0, 2.5, (0.0, 0.6, 0.8))   # transversely isotropic
K₀ = Tens([4.0 0.3 0.1; 0.3 3.0 0.2; 0.1 0.2 2.0])         # anisotropic conductivity
norm(hill_tensor(ell, Cti, x; reltol = 1e-8)), norm(hill_tensor(ell, K₀, x))
```

The same call with symbols, for a sphere of radius ``a`` in a conductor
``k_0\boldsymbol{1}`` at the distance ``r`` along ``\underline{e}_1``:

```@example ellipsoids
import Symbolics
Symbolics.@variables a r k₀
Symbolics.simplify.(components(hill_tensor(Sphere(a), TensISO{3}(k₀), r * 𝐞(1, 3, Int))))
```

The field around an ellipsoidal inhomogeneity ``\mathbb{C}^{I}`` under the
remote strain ``\boldsymbol{E}`` follows in three lines
([theory, section 6](@ref th-hill-exterior)):

```math
\boldsymbol{\varepsilon}^{I} = \big(\mathbb{I}+\mathbb{P}:(\mathbb{C}^{I}-\mathbb{C})\big)^{-1}:\boldsymbol{E} ,
\qquad
\boldsymbol{\tau} = (\mathbb{C}^{I}-\mathbb{C}):\boldsymbol{\varepsilon}^{I} ,
\qquad
\boldsymbol{\varepsilon}(\underline{x}) = \boldsymbol{E}-\mathbb{P}(\underline{x}):\boldsymbol{\tau} .
```

```@example ellipsoids
Cᴵ = 10C₀                                                  # a stiff inhomogeneity
E = inv(C₀) ⊡ (e₁ ⊗ e₁)                                    # under a unit stress along e₁
εᴵ = inv(one(C₀) + hill_tensor(ell, C₀) ⊡ (Cᴵ - C₀)) ⊡ E
τ = (Cᴵ - C₀) ⊡ εᴵ
ε(x) = E - hill_tensor(ell, C₀, x) ⊡ τ
e₁ ⋅ (C₀ ⊡ ε(x)) ⋅ e₁                                      # σ₁₁ at x
```

The strain is ``\boldsymbol{\varepsilon}^{I}`` inside, where the stress is
``\mathbb{C}^{I}:\boldsymbol{\varepsilon}^{I} = \mathbb{C}:\boldsymbol{\varepsilon}^{I}+\boldsymbol{\tau}``.
In conduction the same lines hold with tensors of order 2 and `⋅` in place of
`⊡`. The tutorial [The field around an inclusion](@ref tut-field-around-inclusion)
draws these fields around a pore, a hole and a spheroid.

## Degenerate limits

When an `Ellipsoid` constructor receives a real semi-axis equal to
`Inf` or `0`, it returns the appropriate dedicated type:

| Call | Returned type | See |
| :-- | :-- | :-- |
| `Ellipsoid(Inf, b, c)` with `b, c > 0` | `Cylinder` | [cylindrical inclusions](@ref man-cylindrical-inclusions) |
| `Ellipsoid(a, b, 0)` with `a, b > 0` | `EllipticCrack` | [cracks](@ref man-cracks) |
| `Ellipsoid(Inf, b, 0)` with `b > 0` | `RibbonCrack` | [cracks](@ref man-cracks) |
| `Ellipsoid(Inf, Inf, c)` | `ArgumentError` (slab, out of scope) | |
| `Ellipsoid(a, 0, 0)` | `ArgumentError` (needle, out of scope) | |

The detection is active only for numerical element types; with symbolic
types (`SymPyPythonCall.Sym`, `Symbolics.Num`) call the dedicated constructor
(`Cylinder`, `EllipticCrack`, `RibbonCrack`) explicitly.

## Where to go next

The two families an `Ellipsoid` call redirects to are described next:
[Cylindrical inclusions](@ref man-cylindrical-inclusions) for the fiber limit,
then [Cracks](@ref man-cracks) for the flat one. The tutorial
[Hill polarization tensors in practice](@ref tut-hill-tensors) evaluates the
tensors of this page across shapes and matrix symmetries, and
[The field around an inclusion](@ref tut-field-around-inclusion) the tensor at
a point.
