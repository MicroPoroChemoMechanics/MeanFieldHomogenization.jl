# [The Laplace-Carson approach](@id th-laplace-carson)

!!! info "Before this page"
    [Homogenization schemes](@ref th-homogenization), whose elastic estimates
    are evaluated here at each value of the transform variable.

Linear viscoelasticity comes in two flavors, and `MeanFieldHomogenization`
implements both by entirely separate means.

When the material's properties do not depend on the *age* of the specimen —
only on the elapsed time since loading — the constitutive law is a convolution,
and a transform turns it into a product. That is the **Laplace-Carson approach**
of this page: the correspondence principle reduces the whole viscoelastic
homogenization problem to an elastic one at each value of a transform variable,
solved by the ordinary [`homogenize`](@ref) machinery, with a numerical
inversion to come back to the time domain.

When the properties *do* depend on age — concrete that is still hydrating, a
gel whose volume fraction grows — no transform helps, and the Volterra
operators have to be discretized directly. That is the
[aging approach](@ref th-viscoelasticity), which is strictly more general and
correspondingly more expensive.

The two are related the way a Fourier method is related to a time-stepping
scheme: the transform approach is cheaper and more accurate where it applies, the
direct approach applies always. For a non-aging material they must agree, and
[the three-method comparison](@ref tut-freq-vs-time) checks that they do.

## 1. The transform, and why Carson rather than Laplace

The **Laplace-Carson transform** of a function of time is its Laplace transform
multiplied by the transform variable:

```math
f^{*}(p) \;=\; p\,\hat f(p) \;=\; p\int_0^{\infty} f(t)\,e^{-pt}\,\mathrm{d}t .
```

The extra factor `p` is what makes the convention worth having: it maps a
constant to itself,

```math
f(t) = c \quad\Longrightarrow\quad f^{*}(p) = c ,
```

so an elastic modulus **is** its own transform. Everything written for
elasticity carries over to the transform domain with no bookkeeping factor: a
stiffness stays a stiffness, a Hill tensor stays a Hill tensor, a volume
fraction stays a volume fraction.

The pairs that the [model catalog](@ref man-rheological-models) needs are the
following, ``\operatorname{E}_{a,1}`` being the Mittag-Leffler function and
``\operatorname{E}_1(x)=\int_x^{\infty}\mathrm{e}^{-u}/u\,\mathrm{d}u`` the
exponential integral:

| ``f(t)`` | ``f^{*}(p)`` | appears in |
|:---|:---|:---|
| ``c`` | ``c`` | every elastic channel |
| ``e^{-t/\tau}`` | ``\dfrac{p\tau}{1+p\tau}`` | a Maxwell branch |
| ``1 - e^{-t/\tau}`` | ``\dfrac{1}{1+p\tau}`` | a Kelvin branch |
| ``t`` | ``\dfrac{1}{p}`` | a series dashpot |
| ``\dfrac{t^{a}}{\Gamma(a+1)}`` | ``p^{-a}`` | a parabolic (springpot) element |
| ``\operatorname{E}_{a,1}(-\beta t^{a})`` | ``\dfrac{p^{a}}{p^{a}+\beta}`` | the fractional Zener and Rabotnov kernels |
| ``\ln(1+t/\tau)`` | ``e^{p\tau}\operatorname{E}_1(p\tau)`` | logarithmic creep |

The fifth line is the one that does the most work: it is why
[`ScottBlair`](@ref), [`HuetSayegh`](@ref) and [`Model2S2P1D`](@ref) are
elementary in *both* domains, and hence why 2S2P1D can drive the Volterra approach
and the transform approach with no approximation on either side.

## 2. The correspondence principle

The non-aging constitutive law is the Stieltjes convolution

```math
\boldsymbol{\sigma}(t) = \int_{-\infty}^{t}
   \mathbb{C}(t - s) : \mathrm{d}\boldsymbol{\varepsilon}(s),
```

whose Laplace-Carson transform is a plain product,

```math
\boldsymbol{\sigma}^{*}(p) = \mathbb{C}^{*}(p) : \boldsymbol{\varepsilon}^{*}(p).
```

Transformed, the field equations of the concentration problem — equilibrium,
compatibility, the interface conditions — are *identical* to those of an
elastic problem whose stiffness is ``\mathbb{C}^{*}(p)``, with ``p`` a parameter.
Therefore

> every homogenization scheme, applied at fixed `p` to the transformed moduli,
> yields the transform of the effective relaxation tensor.

In practice this means the viscoelastic problem is solved by code that knows
nothing about viscoelasticity. `MeanFieldHomogenization` needs no separate
scheme implementations for the Laplace-Carson approach: the elastic ones are used
unchanged, and the only requirement is that they be generic in the scalar type
— which they are, and which
`test/Schemes/test_complex_moduli.jl` pins down.

[`homogenize_lc`](@ref) is the thin driver around that observation.

!!! warning "It is the *non-aging* case only"
    The step from convolution to product needs the kernel to depend on ``t - s``
    alone. A kernel ``\mathbb{C}(t, t')`` with genuine age dependence has no such
    factorization, and no amount of care with the transform recovers it. For
    those materials, [`homogenize_alv`](@ref) is the answer, not this page.

## [3. Creep and relaxation: a product here, a convolution there](@id th-lc-creep-relaxation)

The single most useful consequence of the transform is that creep and
relaxation, which are related by a convolution in time,

```math
\int_0^{t} \mathbb{C}(t-s) : \mathrm{d}\mathbb{L}(s) = \mathbb{I}
\qquad\text{for all } t > 0,
```

become exact reciprocals in the transform domain:

```math
\mathbb{L}^{*}(p) : \mathbb{C}^{*}(p) = \mathbb{I}.
```

That identity is what [`carson_creep`](@ref) exploits as its default
implementation, and it is what makes the Kelvin ⇄ Maxwell conversion of the
next section possible at all.

The same asymmetry explains why a viscoelastic Poisson ratio is a
Laplace-Carson object: ``3k^{*} = E^{*}/(1-2\nu^{*})`` is a pointwise identity in ``p``, but in
the time domain the corresponding relation is a Volterra quotient — ``\nu(t)`` does
not divide, it deconvolves. [`YoungPoisson`](@ref) carries that caveat.

## [4. Interlacing: why Kelvin ⇄ Maxwell is exact](@id th-interlacing)

![The two chains the conversion moves between: the generalized Maxwell chain, which carries the relaxation function R(t) on its face, and the generalized Kelvin chain, which carries the creep function J(t). The retardation times σⱼ interlace the relaxation times τⱼ, which is what isolates every root before any arithmetic is done.](../assets/rheology/kelvin_maxwell_conversion.svg)

A generalized Maxwell chain and a generalized Kelvin chain describe the same
material. Since

```math
R^{*}(p) = E_\infty + \sum_{j=1}^{m} E_j\,\frac{p\tau_j}{1+p\tau_j}
```

is a **rational** function of `p`, and `J* = 1/R*`, converting between the two
representations is a partial-fraction decomposition. The reference
implementation in ECHOES does exactly that symbolically: expand
``R^{*}(p)\prod_j (1+p\tau_j)`` into a polynomial and root-find. That is
correct and it is badly conditioned — real relaxation spectra carry dozens of
branches over six to ten decades, and such a polynomial cannot be formed in
floating point without losing its roots.

There is far more structure available than "the roots of a polynomial". Write
``\sigma = -1/p``, a variable of the transform and not a stress. Then

```math
\Phi(\sigma) \;:=\; R^{*}(-1/\sigma)
   \;=\; E_\infty - \sum_j \frac{E_j\tau_j}{\sigma - \tau_j},
\qquad
\Phi'(\sigma) = \sum_j \frac{E_j\tau_j}{(\sigma-\tau_j)^{2}} \;>\; 0
```

for a positive spectrum. The poles ``\tau_j`` are the relaxation times of the
Maxwell chain; the zeros ``\sigma_j`` of ``\Phi``, the poles of
``J^{*} = 1/R^{*}``, will be the retardation times of the Kelvin chain.
``\Phi`` is a Stieltjes function: strictly increasing
between consecutive poles, running from ``-\infty`` to ``+\infty`` across every gap. Counting
sign changes gives the zeros exactly, and they **interlace** the poles:

```math
0 < \tau_1 < \sigma_1 < \tau_2 < \sigma_2 < \dots < \tau_m < [\sigma_m]
```

with the last zero present **iff** ``E_\infty > 0``. There is deliberately *no*
zero in ``(0, \tau_1)``: ``\Phi(0^{+})`` is the glassy modulus, which is positive, and
``\Phi`` only increases from there.

The dual direction is **not** symmetric, and this is the one place an
implementation must not assume it is. With

```math
\Psi(\sigma) \;:=\; J^{*}(-1/\sigma)
   \;=\; J_0 + \sum_j \frac{J_j\,\sigma}{\sigma - \tau_j} - \varphi\,\sigma ,
\qquad \Psi' < 0 ,
```

In this direction the roles are exchanged: the poles ``\tau_j`` are the
retardation times of the Kelvin chain and the zeros ``\sigma_j`` the relaxation
times of the Maxwell chain. ``\Psi(0^{+}) = J_0 > 0`` while
``\Psi(\tau_1^{-}) = -\infty``, so there **is** a zero below the first pole:

```math
0 < \sigma_1 < \tau_1 < \sigma_2 < \tau_2 < \dots < \tau_n < [\sigma_{n+1}]
```

the last one existing **iff** the fluidity ``\varphi > 0``. Hence a *solid*
Kelvin chain with ``n`` branches converts to ``n`` Maxwell branches with
``E_\infty > 0``, while a *fluid* one converts to ``n+1`` branches with
``E_\infty = 0`` — which is the degree count of the rational transform, as it
must be.

Each unknown is thus isolated before any arithmetic happens. Bisection in
``\log\sigma`` then cannot fail, whatever the number of branches or their spread, and
the residues

```math
J_j = \frac{1}{\sigma_j\,\Phi'(\sigma_j)},
\qquad
E_j = -\frac{1}{\sigma_j\,\Psi'(\sigma_j)}
```

are **positive by construction** rather than by luck, because ``\Phi' > 0`` and
``\Psi' < 0``. [`maxwell_to_kelvin`](@ref) and [`kelvin_to_maxwell`](@ref) implement
this; [the tutorial](@ref tut-kelvin-maxwell) draws the interlacing and shows
the round trip staying at `1e-15` out to twenty branches.

### The degenerate branches

A material with no equilibrium spring — a fluid — has its outermost zero at
infinity. That is not a failure mode to guard against; it *is* the series
dashpot of the Kelvin form, and it is recovered exactly as

```math
\varphi \;=\; \frac{1}{R^{*\prime}(0)} \;=\; \frac{1}{\sum_j E_j\tau_j}.
```

Because of this, [`PronyCreep`](@ref) stores a **fluidity** ``\varphi = 1/\eta``
rather than a viscosity, and both Prony types keep their degenerate branches in
named scalar fields rather than inside the vector of the ``\tau_j``. The reason is not
aesthetic: `Inf` inside a vector that is then sorted, exponentiated and
differentiated produces `NaN` partials under `ForwardDiff`, whereas `0` behaves
like any other number.

## [5. Harmonic loading: the complex modulus](@id th-lc-complex-modulus)

A non-aging material is loaded by a strain that oscillates from ``t=0`` on, and
its stress is followed in time; the derivation is that of
[salencon2009](@citet), chapter I, section 8, written here with the notation of
this page. In one dimension the relaxation function ``R(t)``, zero for ``t<0``,
gives

```math
\sigma(t) = \int_{[0,t]} \varepsilon(t-u)\,\mathrm{d}R(u),
```

the measure ``\mathrm{d}R`` carrying the jump ``R(0)`` at ``u=0``. For
``\varepsilon(t) = \varepsilon_0\cos(\omega t)\,H(t) = \varepsilon_0\operatorname{Re}\bigl(\mathrm{e}^{\mathrm{i}\omega t}\bigr)H(t)``
and ``t\ge0``,

```math
\begin{aligned}
\sigma(t) &= \varepsilon_0\operatorname{Re}\Bigl(\mathrm{e}^{\mathrm{i}\omega t}\int_{[0,t]}\mathrm{e}^{-\mathrm{i}\omega u}\,\mathrm{d}R(u)\Bigr)\\
&= \varepsilon_0\operatorname{Re}\bigl(\mathrm{e}^{\mathrm{i}\omega t}R^{*}(\mathrm{i}\omega)\bigr)
 - \varepsilon_0\operatorname{Re}\Bigl(\mathrm{e}^{\mathrm{i}\omega t}\int_{t}^{\infty}\mathrm{e}^{-\mathrm{i}\omega u}\,\mathrm{d}R(u)\Bigr),
\end{aligned}
```

since ``\int_{[0,\infty)}\mathrm{e}^{-pu}\,\mathrm{d}R(u) = p\int_0^\infty R(u)\,\mathrm{e}^{-pu}\,\mathrm{d}u = R^{*}(p)``
by parts. ``R`` being monotonic, the last integral is bounded by
``|R(\infty) - R(t)|`` and vanishes as ``t\to\infty``: the response tends to the
**asymptotic harmonic regime**

```math
\begin{aligned}
\sigma(t) &= \varepsilon_0\operatorname{Re}\bigl(M^{*}(\omega)\,\mathrm{e}^{\mathrm{i}\omega t}\bigr)
= \varepsilon_0\,|M^{*}|\cos(\omega t+\delta),\\
M^{*}(\omega) &= R^{*}(\mathrm{i}\omega) = M' + \mathrm{i}M'' = |M^{*}|\,\mathrm{e}^{\mathrm{i}\delta}.
\end{aligned}
```

The **complex modulus** ``M^{*}`` is the Laplace-Carson transform at ``p=\mathrm{i}\omega``;
``M'`` is the storage modulus, ``M''`` the loss modulus, ``\delta`` the loss angle.
The stress leads the strain by ``\delta``, and in the plane ``(\varepsilon,\sigma)``
the response closes on an ellipse.

![Left: a harmonic strain and the stress it produces, which leads by the loss angle delta and has |M*| times its amplitude; right: the same cycle in the plane (epsilon, sigma), an ellipse whose area is the energy dissipated per cycle](../assets/theory/harmonic_cycle.svg)

**Signs.** For a relaxation function that decreases and is convex, as every
Maxwell chain, ``-R'`` is positive and decreasing. Grouping the half-periods,

```math
\begin{aligned}
M'' &= \int_0^\infty\bigl(-R'(u)\bigr)\sin(\omega u)\,\mathrm{d}u\\
&= \sum_{k\ge0}\int_{2k\pi/\omega}^{(2k+1)\pi/\omega}
\Bigl(-R'(u) + R'\bigl(u+\tfrac{\pi}{\omega}\bigr)\Bigr)\sin(\omega u)\,\mathrm{d}u \ge 0 ,
\end{aligned}
```

and, splitting at ``u=\pi/(2\omega)`` where ``\cos(\omega u)`` first changes sign,

```math
\begin{aligned}
M' &= R(0) + \int_0^{\pi/2\omega} R'(u)\cos(\omega u)\,\mathrm{d}u
 + \int_{\pi/2\omega}^\infty\bigl(-R'(u)\bigr)\bigl(-\cos(\omega u)\bigr)\,\mathrm{d}u\\
&\ge R\Bigl(\frac{\pi}{2\omega}\Bigr) \ge R(\infty),
\end{aligned}
```

the last integral being non-negative by the same grouping. Hence
``0\le\delta<\pi/2``. The two limits are those of the transform:
``M^{*}\to R(\infty)`` as ``\omega\to0`` and ``M^{*}\to R(0)`` as ``\omega\to\infty``,
where ``\delta\to0``.

**Energy per cycle.** With ``\sigma = \varepsilon_0(M'\cos\omega t - M''\sin\omega t)``
and ``\mathrm{d}\varepsilon = -\varepsilon_0\,\omega\sin(\omega t)\,\mathrm{d}t``, the work
supplied over a period, which is dissipated since the state comes back, is

```math
\Delta W = \oint\sigma\,\mathrm{d}\varepsilon = \pi\,\varepsilon_0^2\,M'' ,
```

the area of the ellipse. The energy stored in the storage part, at its largest,
is ``W = \tfrac12\varepsilon_0^2M'``, and their ratio is the loss factor:

```math
\frac{\Delta W}{2\pi\,W} = \frac{M''}{M'} = \tan\delta .
```

When the stress is imposed instead of the strain, the same steps with the
creep function give the complex compliance ``J^{*}(\mathrm{i}\omega) = 1/M^{*}(\omega)``,
by the product rule of [section 3](@ref th-lc-creep-relaxation). The meaning of
these quantities for a system that vibrates, gain, phase, resonance and
attenuation, is set out in the appendix
[The harmonic oscillator](@ref th-harmonic-oscillator).

**The standard linear solid.** The relaxation ``R(t) = E_\infty + E_1\,\mathrm{e}^{-t/\tau}``
([`zener_maxwell`](@ref)) gives
``M^{*} = E_\infty + E_1\,\mathrm{i}\omega\tau/(1+\mathrm{i}\omega\tau)``, hence

```math
\tan\delta = \frac{E_1\,\omega\tau}{E_\infty + (E_\infty + E_1)\,\omega^2\tau^2},
```

largest at ``\omega\tau = \sqrt{E_\infty/(E_\infty+E_1)}``, where it equals
``E_1/\bigl(2\sqrt{E_\infty(E_\infty+E_1)}\bigr)``. The stress computed by the
convolution, transient included, meets the asymptotic regime after a few
relaxation times:

```@example lc_harmonic
using MeanFieldHomogenization, QuadGK, Plots
E∞, E₁, τ, ω = 1.0, 3.0, 1.0, 2.0
model = zener_maxwell(E∞, E₁, τ)
R(t) = E∞ + E₁ * exp(-t / τ)
# σ(t) = R(0) ε(t) + ∫₀ᵗ R′(u) ε(t − u) du for ε(t) = cos ωt
σ(t) = R(0.0) * cos(ω * t) - E₁ / τ * quadgk(u -> exp(-u / τ) * cos(ω * (t - u)), 0, t)[1]
M = complex_modulus(model, ω)
ts = range(0, 8; length = 400)
p1 = plot(ts, σ.(ts); lw = 2, label = "convolution", xlabel = "t / τ", ylabel = "σ / ε₀")
plot!(p1, ts, real.(M .* exp.(im * ω .* ts)); ls = :dash, lw = 2, label = "Re(M* e^(iωt))")
late = range(6, 6 + 2π / ω; length = 200)
p2 = plot(cos.(ω .* late), σ.(late); lw = 2, label = "", xlabel = "ε / ε₀", ylabel = "σ / ε₀", aspect_ratio = :equal)
plot(p1, p2; layout = (1, 2), size = (820, 330), left_margin = 4Plots.mm, bottom_margin = 4Plots.mm)
```

and the area of the loop is ``\pi M''``:

```@example lc_harmonic
loop = quadgk(t -> σ(t) * (-ω * sin(ω * t)), 6, 6 + 2π / ω)[1]
(loop_area = loop, π_M″ = π * imag(M), tan_δ = imag(M) / real(M))
```

## [6. Causality: the relations of Kramers and Kronig](@id th-lc-kramers-kronig)

A response cannot precede its cause. For the complex compliance
``J^{*}(\mathrm{i}\omega) = A(\omega) + \mathrm{i}B(\omega)``, ``A`` even and ``B`` odd in ``\omega``,
this has a precise consequence: seen as a function of a complex ``\omega``, it is
holomorphic in the lower half-plane, and its real and imaginary parts on the
real axis then determine each other [booij1982](@cite):

```math
\begin{aligned}
B(\omega) &= \frac{2\omega}{\pi}\int_0^{\infty}\frac{A(x)-A(\omega)}{x^2-\omega^2}\,\mathrm{d}x,\\
A(\omega) - A(\infty) &= -\frac{2}{\pi}\int_0^{\infty}\frac{xB(x)-\omega B(\omega)}{x^2-\omega^2}\,\mathrm{d}x ,
\end{aligned}
```

``A(\infty) = J(0)`` being the instantaneous compliance; a material that flows
adds the term ``-1/(\eta\omega)`` to the first. A material that dissipates
(``B\ne0``) therefore has a storage that depends on the frequency: dissipation
and dispersion go together, and a measured or fitted storage fixes the loss. The
proofs, which rest on the theorems of Cauchy, the case of a pole at the origin,
a power law and numerical checks are given in the appendix
[Causality and the relations of Kramers and Kronig](@ref th-kramers-kronig).
Every model of [The rheological model library](@ref man-rheological-models)
satisfies them, its poles lying in the upper half-plane.

## 7. Inversion: the hard direction

Going *to* the transform domain is a quadrature. Coming back is not: the
transform smooths, so inverting it amplifies whatever is left of the
arithmetic. There is no way around this, only algorithms with different
trade-offs, and `MeanFieldHomogenization` ships four of them — see
[the manual page](@ref man-laplace-inversion) for how to choose and
[the tutorial](@ref tut-laplace-inversion) for the measurements.

Three properties hold for all of them.

**Accuracy is absolute, not relative.** Every method controls its error against
the *scale* of `f`, not against `f(t)` at the point asked for. Once a
relaxation function has decayed many orders of magnitude below its initial
value, the relative error is unbounded while the absolute one still meets the
method's promise. This is intrinsic, and it is why a viscoelastic **solid** —
whose relaxation function settles on a plateau ``E_\infty > 0`` — is the
comfortable case, and a fluid's tail must be read as an absolute quantity.

**The choice of nodes decides what the transform must support.** Three of the
four algorithms place their nodes off the real axis, so the transform must
accept complex arguments. [`GaverStehfest`](@ref) does not: its nodes are real
and positive. That is a genuine architectural property rather than a detail —
it means a whole [`homogenize_lc`](@ref) sweep runs in *real* arithmetic, which
halves the cost of each scheme evaluation and is the only way to use
`SelfConsistent(algorithm = NewtonDefault())` on this approach, since its
`ForwardDiff` Jacobian cannot carry a `Dual` over a complex scalar.

**Branch cuts are not the obstacle one expects.** The Talbot contours are
Hankel-shaped: they wrap *around* the negative real axis rather than crossing
it, which is precisely how they were designed to handle singularities there.
Every fractional model in the catalog inverts at full accuracy under them.
What actually separates the algorithms is **oscillation** — a rotating phase is
invisible to a method whose nodes are all real.

### Collocation: inversion by fitting

There is a fifth approach that is not a quadrature at all. Given any transform,
[`prony_fit_relaxation`](@ref) fits a Prony series to it by least squares on a
set of collocation points — the Schapery method. The result is not an
approximation of `f(t)` at one point but a **model**: it has a closed-form time
function, an exact dual chain through the conversion above, a
[`ViscoLaw`](@ref) for the aging calculation, and derivatives.

Fitting with a non-negativity constraint on the spectrum is what keeps the
result completely monotone, hence passive. It is also, empirically, the better
fit: on a fractional Zener model the constrained fit is three times more
accurate on the master curve than the unconstrained one, which puts half its
moduli below zero.

## 8. Where each piece lives

| | |
|:---|:---|
| the transform of a model | [`carson_relaxation`](@ref), [`carson_creep`](@ref) — [catalog](@ref man-rheological-models) |
| the complex modulus | [`complex_modulus`](@ref), [`storage_modulus`](@ref), [`loss_modulus`](@ref), [`loss_factor`](@ref) |
| back to the time domain | [`inverse_carson`](@ref) — [manual](@ref man-laplace-inversion) |
| the exact chain conversion | [`maxwell_to_kelvin`](@ref), [`kelvin_to_maxwell`](@ref) |
| fitting a chain to a transform | [`prony_fit_relaxation`](@ref), [`prony_fit_creep`](@ref) |
| homogenizing on this approach | [`homogenize_lc`](@ref) |
| the aging alternative | [`homogenize_alv`](@ref) — [theory](@ref th-viscoelasticity) |

## Where to go next

What a complex modulus means for a structure that vibrates, its gain, its
phase, its resonance and the attenuation of a wave, is the subject of the
appendix [The harmonic oscillator](@ref th-harmonic-oscillator), and the
proofs of section 6 that of
[Causality and the relations of Kramers and Kronig](@ref th-kramers-kronig).
The next page,
[Aging linear Volterra behavior](@ref th-viscoelasticity), treats
the materials this approach cannot, those whose kernel depends on the age at
loading, by discretizing the Volterra operators directly. The rheological models
whose transforms are used here are listed in
[The rheological model library](@ref man-rheological-models).

- [Generalized Kelvin ⇄ generalized Maxwell](@ref tut-kelvin-maxwell) — the
  exact conversion of §4 carried out on a chain.
- [Frequency or time? Three approaches to the same viscoelastic composite](@ref tut-freq-vs-time)
  — this approach checked against the aging one on a non-aging material.
