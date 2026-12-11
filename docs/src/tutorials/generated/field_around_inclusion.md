```@meta
EditURL = "../../../../scripts/116_field_around_inclusion.jl"
```

# [The field around an inclusion](@id tut-field-around-inclusion)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/116_field_around_inclusion.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/116_field_around_inclusion.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/116_field_around_inclusion.jl`, runs it end to end.

!!! info "Before this page"
    The tutorial [Hill polarization tensors in practice](@ref tut-hill-tensors),
    where the uniform tensor of an ellipsoid is computed, and the theory page
    [The Hill tensor outside an ellipsoid](@ref th-hill-exterior), which
    derives the tensor at a point used below; its syntax is in
    [The Hill tensor at a point](@ref man-hill-at-a-point).

An ellipsoidal inhomogeneity ``\mathbb{C}^{I}`` in an infinite matrix
``\mathbb{C}`` loaded by the remote strain ``\boldsymbol{E}`` is strained
uniformly, by ``\boldsymbol{\varepsilon}^{I}``, and acts on the matrix as the
uniform polarization ``\boldsymbol{\tau}``
([theory, section 6](@ref th-hill-exterior)):

```math
\boldsymbol{\varepsilon}^{I} = \big(\mathbb{I}+\mathbb{P}:(\mathbb{C}^{I}-\mathbb{C})\big)^{-1}:\boldsymbol{E} ,
\qquad
\boldsymbol{\tau} = (\mathbb{C}^{I}-\mathbb{C}):\boldsymbol{\varepsilon}^{I} ,
\qquad
\boldsymbol{\varepsilon}(\underline{x}) = \boldsymbol{E}-\mathbb{P}(\underline{x}):\boldsymbol{\tau} ,
```

where ``\mathbb{P}`` is the uniform Hill tensor of the ellipsoid and
``\mathbb{P}(\underline{x})`` = `hill_tensor(ell, C, x)` the tensor at the
point ``\underline{x}``, equal to ``\mathbb{P}`` inside. The stress is
``\mathbb{C}:\boldsymbol{\varepsilon}`` in the matrix and
``\mathbb{C}^{I}:\boldsymbol{\varepsilon}^{I} = \mathbb{C}:\boldsymbol{\varepsilon}^{I}+\boldsymbol{\tau}``
inside, so that everywhere

```math
\boldsymbol{\sigma}(\underline{x}) = \mathbb{C}:\boldsymbol{\varepsilon}(\underline{x})
+ \chi(\underline{x})\,\boldsymbol{\tau} ,
```

with ``\chi`` the indicator function of the inclusion. These lines are applied
below to a pore in a conductor, a hole in a plate and a spheroid in a solid.

````@example field_around_inclusion
using MeanFieldHomogenization
using TensND
using LinearAlgebra
using ForwardDiff
using Printf
using Plots
gr();

default(; left_margin = 5Plots.mm, bottom_margin = 5Plots.mm)
````

## An insulating pore in a conductor

In conduction the same lines hold with tensors of order 2 and the simple
contraction ([the dictionary](@ref th-notation-sigma-q)): under the remote
gradient ``\underline{H}``, a sphere of conductivity ``\boldsymbol{K}^{I}`` in
the matrix ``\boldsymbol{K}`` gives

```math
\underline{\operatorname{grad}}\,T^{I} = \big(\boldsymbol{1}+\boldsymbol{P}\cdot(\boldsymbol{K}^{I}-\boldsymbol{K})\big)^{-1}\cdot\underline{H} ,
\qquad
\underline{\tau} = (\boldsymbol{K}^{I}-\boldsymbol{K})\cdot\underline{\operatorname{grad}}\,T^{I} ,
\qquad
\underline{\operatorname{grad}}\,T(\underline{x}) = \underline{H}-\boldsymbol{P}(\underline{x})\cdot\underline{\tau} .
```

Inside, ``\boldsymbol{P}(\underline{x}) = \boldsymbol{P}`` and the last line
gives back ``\underline{\operatorname{grad}}\,T^{I}``. The function below
returns the field ``\underline{x}\mapsto\underline{\operatorname{grad}}\,T(\underline{x})``;
`one(K)` is the identity of the type of `K`.

````@example field_around_inclusion
"The gradient field around the inclusion `ell` of conductivity `Kᴵ` in the matrix `K`, under the remote gradient `H`."
function gradient_field(ell, K, Kᴵ, H)
    gradTᴵ = inv(one(K) + hill_tensor(ell, K) ⋅ (Kᴵ - K)) ⋅ H
    τ = (Kᴵ - K) ⋅ gradTᴵ
    return x -> H - hill_tensor(ell, K, x) ⋅ τ
end
nothing #hide
````

A pore of radius ``a = 1`` carries no current, ``\boldsymbol{K}^{I} = 0``, in
a matrix of conductivity ``k_0 = 1``, under a unit gradient along
``\underline{e}_3``. The gradient along that axis,
``\underline{x} = r\,\underline{e}_3``, and along an equatorial ray,
``\underline{x} = r\,\underline{e}_1``:

````@example field_around_inclusion
a = 1.0
k₀ = 1.0
K = TensISO{3}(k₀)
e₁, e₂, e₃ = (𝐞(i, 3, Float64) for i in 1:3)
H = e₃
gradT = gradient_field(Sphere(a), K, 0 * K, H)
r = range(0, 4a; length = 401)
on_equator = [gradT(ρ * e₁) ⋅ H for ρ in r]
on_axis = [gradT(ρ * e₃) ⋅ H for ρ in r]
plot(
    r / a, on_equator; lw = 2, color = :crimson, label = "equator, x = r e₁",
    xlabel = "r / a", ylabel = "∂T/∂x₃ / H", legend = :right, size = (640, 400)
)
plot!(r / a, on_axis; lw = 2, color = :navy, label = "axis, x = r e₃")
hline!([1.0]; lw = 1, ls = :dot, color = :black, label = "remote")
vline!([1.0]; lw = 1, ls = :dash, color = :grey, label = "")
````

Inside the pore the gradient is uniform. Outside, it is concentrated on the
equator, where the current flows around the pore, and it vanishes at the
poles, where the normal flux of an insulator is zero and the tangential
gradient is zero by symmetry. On the equator, matrix side, and at the center:

````@example field_around_inclusion
gradT(nextfloat(a) * e₁) ⋅ H, gradT(0 * e₁) ⋅ H
````

The two values coincide: across the equator the normal is ``\underline{e}_1``,
and the tangential component ``\partial T/\partial x_3`` is continuous.

The same function with symbols gives the profiles. The tensor at a point
outside the sphere is written in closed form
([theory, section 5](@ref th-hill-exterior)); the lengths are counted in
radii, ``\rho = r/a``; a rational radius (an integer one is converted to a
float), an integer identity and integer basis vectors keep the fractions
exact.

````@example field_around_inclusion
import Symbolics
Symbolics.@variables ρ κ
Ks = κ * TensISO{3}(1)
e₁, e₃ = 𝐞(1, 3, Int), 𝐞(3, 3, Int)
gradTs = gradient_field(Sphere(1 // 1), Ks, 0 * Ks, e₃)
equator = Symbolics.simplify(gradTs(ρ * e₁) ⋅ e₃)
axial = Symbolics.simplify(gradTs(ρ * e₃) ⋅ e₃)
equator, axial
````

that is, for ``\rho > 0``, ``1 + 1/(2\rho^3)`` on the equator and
``1 - 1/\rho^3`` on the axis, whatever the conductivity ``\kappa``. On the
boundary, ``\rho = 1``:

````@example field_around_inclusion
Symbolics.simplify.(Symbolics.substitute.((equator, axial), Ref(Dict(ρ => 1))))
````

## An elliptic hole in a plate

The stress field is built as the gradient field, with the stiffness of the
matrix and the indicator ``\chi`` of the inclusion:

````@example field_around_inclusion
"The stress field around the inclusion `ell` of stiffness `Cᴵ` and indicator `χ` in the matrix `C`, under the remote stress `Σ`."
function stress_field(ell, C, Cᴵ, Σ, χ)
    E = inv(C) ⊡ Σ
    εᴵ = inv(one(C) + hill_tensor(ell, C) ⊡ (Cᴵ - C)) ⊡ E
    τ = (Cᴵ - C) ⊡ εᴵ
    return x -> C ⊡ (E - hill_tensor(ell, C, x) ⊡ τ) + χ(x) * τ
end

"The indicator of the ellipsoid of semi-axis `aᵢ` along `eᵢ`, for each pair `(aᵢ, eᵢ)`: `x ⋅ B⁻¹ ⋅ x ≤ 1`."
function indicator(semi_axes...)
    B⁻¹ = sum(e ⊗ e / a^2 for (a, e) in semi_axes)
    return x -> x ⋅ B⁻¹ ⋅ x ≤ 1
end
nothing #hide
````

In the plane, an `Ellipsoid(a, b)` is an ellipse of semi-axes ``a \ge b``,
its major axis along ``\underline{e}_1``, and the stiffness is that of the
plane, of bulk modulus ``k`` and shear modulus ``\mu``; the basis vectors of
the plane are `𝐞(i, 2, Float64)`. A hole, ``\mathbb{C}^{I} = 0``, of minor semi-axis
``b = 1``, is pulled by the remote stress
``\boldsymbol{\Sigma} = \Sigma\,\underline{e}_2\otimes\underline{e}_2``, normal
to its major axis, with ``\Sigma = 1``. The normal stress across the ligament
ahead of the tip ``x_1 = a`` is ``\sigma_{22} = \boldsymbol{\sigma}:\boldsymbol{\Sigma}``.

````@example field_around_inclusion
k, μ = 1.0, 0.4
C = iso_stiffness(Val(2), k, μ)
e₁, e₂ = 𝐞(1, 2, Float64), 𝐞(2, 2, Float64)
Σ = e₂ ⊗ e₂
b = 1.0
hole_stress(C, Σ, a, b) = stress_field(Ellipsoid(a, b), C, 0 * C, Σ, indicator((a, e₁), (b, e₂)))
nothing #hide
````

The tip is taken four roundings past ``x_1 = a``, so that it lies in the
matrix for any ``a``. Along the ligament,
``\underline{x} = x_1\,\underline{e}_1`` with ``x_1 > a``, for four ratios
``a/b``:

````@example field_around_inclusion
tip(a) = nextfloat(1.0, 4) * a * e₁
ratios = (1, 2, 3, 5)
s = range(0, 4; length = 401)
fig_ligament = plot(; xlabel = "(x₁ - a) / b", ylabel = "σ₂₂ / Σ", legend = :topright, size = (640, 400))
for c in ratios
    σ = hole_stress(C, Σ, c * b, b)
    plot!(fig_ligament, s, [σ(tip(c * b) + sᵢ * b * e₁) ⊡ Σ for sᵢ in s]; lw = 2, label = "a/b = $c")
end
hline!(fig_ligament, [1.0]; lw = 1, ls = :dot, color = :black, label = "remote")
fig_ligament
````

The flatter the hole, the higher the peak and the steeper its fall near the
tip, whose radius of curvature is ``b^2/a``; farther away, the disturbance
extends over a distance of the order of ``a``. At the tip, the concentration is
``1 + 2a/b``, from the solution of [muskhelishvili1977](@citet), section 82a,
example 1:

````@example field_around_inclusion
println("a/b   σ₂₂(tip)/Σ   1 + 2a/b")
for c in ratios
    @printf "%d     %9.6f    %d\n" c hole_stress(C, Σ, c * b, b)(tip(c * b)) ⊡ Σ 1 + 2c
end
````

The derivative of the tip stress with respect to ``a``, by ForwardDiff
through the whole computation (the uniform Hill tensor, the confocal
parameter of the point, the tensor at the point), against ``2/b``, at
``a = 3b``:

````@example field_around_inclusion
ForwardDiff.derivative(a -> hole_stress(C, Σ, a, b)(tip(a)) ⊡ Σ, 3b), 2 / b
````

The application [The elliptic hole](@ref app-elliptic-hole) computes the
stress along the edge of the same hole by a conformal map, in an isotropic
and in an anisotropic plate.

## A spheroidal inhomogeneity in a solid

A prolate spheroid of semi-axes ``a = 1`` across and ``c = 2`` along
``\underline{e}_3`` sits in an isotropic matrix of Young's modulus 1 and
Poisson's ratio ``1/4``, under the remote stress
``\boldsymbol{\Sigma} = \Sigma\,\underline{e}_3\otimes\underline{e}_3`` along
its axis, with ``\Sigma = 1``. Two inhomogeneities, ten times stiffer and ten
times softer than the matrix. The points of the meridian plane are
``x_1\,\underline{e}_1 + x_3\,\underline{e}_3``, and
``\sigma_{33} = \boldsymbol{\sigma}:\boldsymbol{\Sigma}``.

````@example field_around_inclusion
a, c = 1.0, 2.0
e₁, e₂, e₃ = (𝐞(i, 3, Float64) for i in 1:3)
spheroid = Ellipsoid(a, a, c)
χ = indicator((a, e₁), (a, e₂), (c, e₃))
C = iso_stiffness_young_poisson(1.0, 0.25)
Σ = e₃ ⊗ e₃

"The values of `σ(x) ⊡ Σ` on the grid `x₁ × x₃` of the meridian plane."
on_meridian(σ, Σ, x₁, x₃) = [σ(x * e₁ + z * e₃) ⊡ Σ for z in x₃, x in x₁]

stiff_field = stress_field(spheroid, C, 10C, Σ, χ)
soft_field = stress_field(spheroid, C, C / 10, Σ, χ)
x₁ = range(-3, 3; length = 121)
x₃ = range(-4, 4; length = 161)
stiff = on_meridian(stiff_field, Σ, x₁, x₃)
soft = on_meridian(soft_field, Σ, x₁, x₃)
nothing #hide
````

The two maps share one color scale; the white line is the boundary of the
spheroid.

````@example field_around_inclusion
θ = range(0, 2π; length = 200)
outline = (a * sin.(θ), c * cos.(θ))
clims = extrema(vcat(vec(stiff), vec(soft)))
panels = map((stiff => "ten times stiffer", soft => "ten times softer")) do (m, title)
    p = heatmap(
        x₁, x₃, m; aspect_ratio = :equal, clims, color = :viridis, title,
        xlabel = "x₁ / a", ylabel = "x₃ / a", colorbar_title = "σ₃₃ / Σ",
        xlims = extrema(x₁), ylims = extrema(x₃)
    )
    plot!(p, outline...; lw = 1.5, color = :white, label = "")
end
plot(panels...; layout = (1, 2), size = (980, 520))
````

The stiff spheroid draws the load into itself and unloads the matrix along
its sides; the soft one sheds the load to the matrix around its equator. The
stress inside, uniform, then on the equator and at the pole, matrix side:

````@example field_around_inclusion
for (name, σ) in (("stiff", stiff_field), ("soft", soft_field))
    @printf "%-6s inside %.3f   equator %.3f   pole %.3f\n" name σ(0 * e₁) ⊡ Σ σ(nextfloat(a) * e₁) ⊡ Σ σ(nextfloat(c) * e₃) ⊡ Σ
end
````

At the pole the normal is ``\underline{e}_3`` and ``\sigma_{33}``, a normal
traction, is continuous: the matrix carries the stress of the inclusion.

The matrix may be of any symmetry. A transversely isotropic matrix three
times stiffer along an axis ``\underline{n}`` tilted by ``\pi/4`` from
``\underline{e}_3`` in the meridian plane, given by its engineering constants
(transverse and axial Young's moduli 1 and 3, Poisson's ratios ``1/4``, axial
shear modulus ``0.4``, that of the isotropic matrix):

````@example field_around_inclusion
n = (sin(π / 4), 0.0, cos(π / 4))
Cti = ti_from_constants(1.0, 3.0, 0.25, 0.25, 0.4, n; form = :engineering, role = :stiffness)
nothing #hide
````

The tensor at a point is then an integral over a band of directions, computed
by quadrature ([theory, section 2](@ref th-hill-exterior)), about a
millisecond per point: the grid is coarser.

````@example field_around_inclusion
x₁c = range(-3, 3; length = 31)
x₃c = range(-4, 4; length = 41)
t = @elapsed stiff_ti = on_meridian(stress_field(spheroid, Cti, 10C, Σ, χ), Σ, x₁c, x₃c)
@printf "%d points in %.1f s\n" length(stiff_ti) t
p = heatmap(
    x₁c, x₃c, stiff_ti; aspect_ratio = :equal, color = :viridis,
    title = "ten times stiffer, TI matrix (axis n dashed)", xlabel = "x₁ / a", ylabel = "x₃ / a",
    colorbar_title = "σ₃₃ / Σ", xlims = extrema(x₁c), ylims = extrema(x₃c), size = (560, 520)
)
plot!(p, outline...; lw = 1.5, color = :white, label = "")
plot!(p, [-3n[1], 3n[1]], [-3n[3], 3n[3]]; lw = 1, ls = :dash, color = :white, label = "")
````

The map loses its symmetry about ``\underline{e}_3``; its largest difference
with its mirror image ``x_1\mapsto -x_1``, in units of ``\Sigma``:

````@example field_around_inclusion
maximum(abs, stiff_ti - reverse(stiff_ti; dims = 2))
````

## Where to go next

The fields above are those of one inclusion. Averaged over the orientations
of a population, the tensors of single inclusions enter the schemes:
[Symmetrization showcase: exact average vs best-fit projection](@ref tut-symmetrization)
compares two ways of taking that average. The interaction of two
inclusions, which the tensor at a point gives exactly between an ellipsoid
and a point, is the subject of
[Two-inclusion interaction tensors](@ref th-interaction).

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

