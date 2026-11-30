# [Derivatives and sensitivities](@id tut-sensitivities)

!!! info "Before this page"
    The tutorial [A first homogenization](@ref tut-first-estimate), whose RVE is
    differentiated below, and the manual page
    [Sensitivities — autodiff via ForwardDiff](@ref man-sensitivities), where the
    lenses used here are described in full. The principle, and the way dual
    numbers go through each kind of estimate, are in
    [Derivatives by automatic differentiation](@ref th-autodiff).

Every scheme in `MeanFieldHomogenization` is ordinary, generic Julia code — no
finite differences, no symbolic engine, no hand-written Jacobians. That
means [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl) can
differentiate **any** homogenization result with respect to **any**
scalar input — a volume fraction, a modulus, a geometric parameter — at
machine precision, simply by running the same code on `Dual` numbers
instead of `Float64`.

## Parameter lenses

`MeanFieldHomogenization` exposes `derivative`, `gradient`, and `jacobian`, each
taking a *lens* describing which scalar input to differentiate against,
plus an `indexer` selecting a scalar output from the resulting tensor:

```@example tutsens
using MeanFieldHomogenization
using ForwardDiff
using TensND
using LinearAlgebra

rve = RVE()
add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => iso_stiffness(30.0, 10.0)); fraction = :rest)
add_phase!(rve, :I, Ellipsoid(1.0), Dict(:C => iso_stiffness(60.0, 20.0)); fraction = 0.2)

idxC = C -> canonical_components(C)[1, 1, 1, 1]

∂f = derivative(rve, MoriTanaka(), amount(:I); indexer = idxC)          # ∂C[1111]/∂f_I
∂k = derivative(rve, MoriTanaka(), property(:I, :C, :k); indexer = idxC)  # ∂C[1111]/∂k_I
(∂f, ∂k)
```

`amount(:I)` is the phase's volume fraction (or crack density), and
`property(:I, :C, :k)` its bulk modulus — see
[the manual](@ref man-sensitivities-lenses) for the full
list, including `geometry` (a semi-axis, say) and `shape_param` (a
distribution-shape field). Several lenses combine into a `gradient`:

```@example tutsens
∇ = gradient(rve, MoriTanaka(), [amount(:I), property(:I, :C, :k)]; indexer = idxC)
```

!!! note "A symmetric shape has no first-order geometric sensitivity"
    Differentiating w.r.t. a semi-axis of a *sphere* returns exactly
    zero — the derivative respects the shape's own symmetry. A
    non-trivial geometric sensitivity needs an already non-degenerate
    (triaxial, prolate, or oblate) starting shape.

## The generic closure fallback

Whatever a lens cannot express — a composite parameter, a custom
inclusion field — can still be differentiated by writing an ordinary
closure and passing it to [`sensitivity`](@ref):

```@example tutsens
f_eval = K_inc -> begin
    r = RVE()
    add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(3 * 30.0, 2 * 10.0)); fraction = :rest)
    add_phase!(r, :I, Ellipsoid(1.0), Dict(:C => TensISO{3}(K_inc, 2 * 20.0)); fraction = 0.2)
    return idxC(homogenize(r, MoriTanaka()))
end
sensitivity(f_eval, 3 * 60.0)
```

`sensitivity` auto-detects derivative vs. gradient vs. Jacobian from the
shape of its input and output — this is what the lens-based
`derivative`/`gradient`/`jacobian` do internally, exposed for cases the
lenses do not cover.

## Validation against a closed form

Mori–Tanaka has a known closed-form sensitivity of the effective bulk
modulus to volume fraction [christensen1990](@cite):

```math
\frac{\partial k_{\mathrm{MT}}}{\partial f} =
\Delta k\;\frac{\zeta_m(\zeta_m+\Delta k)}{D^2},
\qquad
\zeta_m = k_m+\tfrac{4}{3}\mu_m,
\qquad
D = \zeta_m+(1-f)\,\Delta k.
```

```@example tutsens
k_m, μ_m = 10.0, 5.0
k_i, μ_i = 40.0, 20.0
ζm = k_m + 4μ_m / 3
Δk = k_i - k_m
𝟏 = TensISO{3}(1.0)
bulk = C -> (𝟏 ⊡ C ⊡ 𝟏) / 9          # 𝟏 : ℂ : 𝟏 / 9

for f in (0.05, 0.1, 0.2, 0.3, 0.4)
    r = RVE()
    add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => iso_stiffness(k_m, μ_m)); fraction = :rest)
    add_phase!(r, :I, Ellipsoid(1.0), Dict(:C => iso_stiffness(k_i, μ_i)); fraction = f)
    ∂_ad = derivative(r, MoriTanaka(), amount(:I); indexer = bulk)
    D = ζm + (1 - f) * Δk
    ∂_cf = Δk * ζm * (ζm + Δk) / D^2
    println("f=", f, "  AD=", round(∂_ad, digits = 6), "  closed form=", round(∂_cf, digits = 6))
end
```

The two match to machine precision. Because this holds for *every*
scheme, not just Mori–Tanaka, `ForwardDiff` derivatives of
`homogenize` are a reliable building block for anything downstream that
needs a sensitivity — including, as the next tutorial shows, a
macroscopic strength criterion built entirely from such derivatives.

## An anisotropic matrix: three algorithms, one derivative

In a matrix of arbitrary anisotropy the Hill tensor has no closed form, and
[`hill_tensor`](@ref) offers three algorithms: nested quadratures
(`method = :nestedquadgk`, the automatic choice), an adaptive cubature
(`:decuhr`) and the residue theorem (`:residues`). The first two differentiate
their integrand. The third locates the roots of a polynomial, which are not
differentiable where they meet, and obtains the derivatives from the same roots
counted with a higher multiplicity
([Derivatives of the residue sums](@ref th-hill-residue-derivatives)). The three
are independent evaluations of the same derivative, here that of
``\mathbb{P}`` with respect to the smallest semi-axis of an ellipsoid in a
triclinic matrix, held to a centered difference of step ``h = \epsilon^{1/3} c``,
the step that balances its truncation and rounding errors.

```@example tutsens
import DECUHR, Integrals      # the `:decuhr` algorithm is an extension

C_tri = TensND.from_mandel([
    210.0 80.0 75.0 5.0 4.0 3.0;
    80.0 195.0 90.0 -2.0 3.0 -1.0;
    75.0 90.0 220.0 1.0 -2.0 2.0;
    5.0 -2.0 1.0 60.0 2.5 1.5;
    4.0 3.0 -2.0 2.5 65.0 -1.0;
    3.0 -1.0 2.0 1.5 -1.0 55.0
], TensND.CanonicalBasis{3, Float64}())

hill(c, method; abstol = 1.0e-12, reltol = 1.0e-10) = canonical_components(
    hill_tensor(Ellipsoid(1.0, 0.6, c), C_tri; method = method, abstol = abstol, reltol = reltol)
)

c₀ = 0.3
h = cbrt(eps()) * c₀
reference = (hill(c₀ + h, :residues) - hill(c₀ - h, :residues)) / (2h)
gap(dP) = round(norm(dP - reference) / norm(reference); sigdigits = 2)
for method in (:nestedquadgk, :residues)
    println(rpad(method, 14), gap(ForwardDiff.derivative(c -> hill(c, method), c₀)))
end
# The adaptive cubature at the tolerances it is meant for.
println(rpad(:decuhr, 14), gap(ForwardDiff.derivative(c -> hill(c, :decuhr; abstol = 1.0e-10, reltol = 1.0e-8), c₀)))
```

Each line is the relative gap between the derivative by dual numbers and the
centered difference. For the nested quadratures and the residues it is that of
the centered difference itself, of the order of ``h^2``; the adaptive cubature
stops at the tolerance it was given. The same holds for the crack opening
tensor of [`cod_tensor`](@ref), whose three algorithms take the same keywords.

## Where to go next

[From derivatives to a strength criterion](@ref tut-strength-criteria) uses these
derivatives to build a macroscopic strength criterion of a porous solid. The
same lenses differentiate a time-domain calculation in
[Derivatives through the aging-viscoelastic calculation](@ref tut-alv-sensitivities),
and the full list of lenses and indexers is given in
[Sensitivities — autodiff via ForwardDiff](@ref man-sensitivities).

Next in this chapter: [One derivative, several approaches](@ref tut-derivative-routes) — the coefficient of a tensor in each symmetry class that contains it, and the chain rule that relates the derivatives taken in two classes.
