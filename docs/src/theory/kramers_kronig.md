# [Causality and the relations of Kramers and Kronig](@id th-kramers-kronig)

!!! info "Before this page"
    [Holomorphic functions and conformal maps](@ref th-holomorphic-functions),
    sections 4 and 5 (the theorems of Cauchy and of the residues, Cauchy
    integrals on the real axis), and the complex modulus of
    [The Laplace-Carson approach](@ref th-lc-complex-modulus).

A response cannot precede its cause. This appendix proves that, for a
viscoelastic material, this makes the complex compliance holomorphic in a
half-plane, and that its real and imaginary parts then determine each other
[booij1982](@cite); the relations are used in
[section 6 of The Laplace-Carson approach](@ref th-lc-kramers-kronig).

## 1. The impulse response and the complex compliance

The creep law is written with the impulse response ``G = J'``, the derivative
being taken in the sense of distributions (it carries ``J(0)\,\delta`` at
``t=0``), and ``G(t) = 0`` for ``t<0``:

```math
\begin{aligned}
\varepsilon &= G\ast\sigma ,\\
\tilde G(\omega) &= \int_{-\infty}^{\infty}G(t)\,\mathrm{e}^{-\mathrm{i}\omega t}\,\mathrm{d}t = J^{*}(\mathrm{i}\omega) ,\\
G(t) &= \frac{1}{2\pi}\int_{-\infty}^{\infty}\tilde G(\omega)\,\mathrm{e}^{\mathrm{i}\omega t}\,\mathrm{d}\omega .
\end{aligned}
```

A stress ``\sigma_0\,\mathrm{e}^{\mathrm{i}\omega t}`` gives the strain
``\tilde G(\omega)\,\sigma_0\,\mathrm{e}^{\mathrm{i}\omega t}``: ``\tilde G = A + \mathrm{i}B`` is the
complex compliance, ``A`` even and ``B`` odd in ``\omega`` since ``G`` is real.
For the Kelvin-Zener solid, a spring ``E`` in series with a Kelvin unit
``(E_1, \tau_1)`` ([`zener_kelvin`](@ref)),

```math
J(t) = \frac1E + \frac{1}{E_1}\bigl(1-\mathrm{e}^{-t/\tau_1}\bigr),
\qquad
\tilde G(z) = \frac1E + \frac{1}{E_1\,(1+\mathrm{i}z\tau_1)} ,
```

whose only pole, ``z=\mathrm{i}/\tau_1``, lies in the upper half-plane.
With the time dependence ``\mathrm{e}^{-\mathrm{i}\omega t}`` of the physicists, every
statement below holds with the two half-planes exchanged.

## 2. Causality is holomorphy in the lower half-plane

**From causality to holomorphy.** For ``\operatorname{Im}z\le0`` and ``t\ge0``,
``|\mathrm{e}^{-\mathrm{i}zt}| = \mathrm{e}^{t\operatorname{Im}z}\le1``. When ``G`` is integrable, the
Dirac mass at ``t=0`` included, which is the case of a solid, the integral

```math
\tilde G(z) = \int_0^{\infty}G(t)\,\mathrm{e}^{-\mathrm{i}zt}\,\mathrm{d}t
```

therefore converges in the closed lower half-plane, and it can be
differentiated under the integral sign where ``\operatorname{Im}z<0``: ``\tilde G`` is
holomorphic there. Only the vanishing of ``G`` for ``t<0`` was used.

**From holomorphy to causality.** Let ``\tilde G`` be holomorphic in
``\operatorname{Im}z\le0`` and tend there to a constant ``G_0`` as ``|z|\to\infty``. The
inverse transform of ``G_0`` is ``G_0\,\delta``, which vanishes for ``t<0``, so it
remains to show that ``\int(\tilde G(\omega)-G_0)\,\mathrm{e}^{\mathrm{i}\omega t}\,\mathrm{d}\omega = 0`` for
``t<0``. For ``t<0`` the factor ``\mathrm{e}^{\mathrm{i}\omega t}`` decays below the axis: the
segment ``[-R, R]`` is closed by the half-circle ``C_R``,
``z = R\,\mathrm{e}^{-\mathrm{i}\theta}``, ``0\le\theta\le\pi``, inside which the integrand is
holomorphic (figure, left).

![Left: for t < 0 the segment from −R to R is closed below by the half-circle C_R; the pole i/τ₁ of the Kelvin-Zener compliance lies above, outside, and G(t) = 0. Right: for t > 0 the contour is closed above and encloses the pole, whose residue gives G(t)](../assets/theory/kk_causality.svg)

By Cauchy's theorem the integral over the segment is minus that over ``C_R``.
With ``M(R) = \max_\theta|\tilde G(R\mathrm{e}^{-\mathrm{i}\theta}) - G_0|``,
``|\mathrm{e}^{\mathrm{i}tz}| = \mathrm{e}^{tR\sin\theta}`` on ``C_R`` and the inequality of Jordan,
``\sin\theta\ge2\theta/\pi`` on ``[0,\pi/2]`` (the sine is concave there, above its
chord),

```math
\begin{aligned}
\Bigl|\int_{C_R}\bigl(\tilde G(z)-G_0\bigr)\mathrm{e}^{\mathrm{i}tz}\,\mathrm{d}z\Bigr|
&\le 2M(R)\int_0^{\pi/2}R\,\mathrm{e}^{2tR\theta/\pi}\,\mathrm{d}\theta\\
&= \pi M(R)\,\frac{1-\mathrm{e}^{tR}}{-t}
\xrightarrow[R\to\infty]{} 0 \quad (t<0),
\end{aligned}
```

the factor ``2`` collecting the two quarters of ``C_R``, symmetric about
``\theta=\pi/2``. The bound needs only ``M(R)\to0``, not a decay rate.

```@example kk
using MeanFieldHomogenization, QuadGK, Plots
θ = range(0, π / 2; length = 100)
plot(θ, [sin.(θ) 2θ / π]; lw = 2, label = ["sin θ" "2θ/π"], xlabel = "θ",
    xticks = ([0, π / 4, π / 2], ["0", "π/4", "π/2"]), size = (420, 300), legend = :topleft)
```

For ``t>0`` the contour is closed above instead (figure, right), where it
encloses the poles of ``\tilde G``. For the Kelvin-Zener solid, the residue at
``\mathrm{i}/\tau_1`` of ``\mathrm{e}^{\mathrm{i}zt}/\bigl(E_1(1+\mathrm{i}z\tau_1)\bigr)`` is
``\mathrm{e}^{-t/\tau_1}/(\mathrm{i}E_1\tau_1)``, and

```math
G(t) = \frac{2\pi\mathrm{i}}{2\pi}\,\frac{\mathrm{e}^{-t/\tau_1}}{\mathrm{i}E_1\tau_1}
= \frac{\mathrm{e}^{-t/\tau_1}}{E_1\,\tau_1}
= J'(t) \qquad (t>0) .
```

The poles of a causal material lie in the upper half-plane; one in the lower
half-plane would give a response before the load.

## 3. The relations on the whole axis

Let ``\tilde G`` be holomorphic in the lower half-plane and tend to ``0`` at
infinity there; a limit ``G_\infty`` is first subtracted, and the relations below
apply to ``\tilde G - G_\infty``. For a real ``\omega``, the function
``\tilde G(\xi)/(\xi-\omega)`` is holomorphic in the lower half-plane but singular at
``\xi=\omega``, on the axis. The contour of section 2 is indented below ``\omega``
by a half-circle ``C_\epsilon`` (figure; the indentation at ``0`` is for
section 5), so that the singularity lies outside.

![The real axis indented below 0 and below ω by small half-circles, then closed below by the half-circle C_R; the function G̃(ξ)/(ξ − ω) is holomorphic inside](../assets/theory/kk_indented.svg)

The integral over the closed contour is zero. That over ``C_R`` vanishes as
``R\to\infty``, its integrand being ``o(1/R)`` on a length ``\pi R``. On ``C_\epsilon``,
``\xi = \omega + \epsilon\,\mathrm{e}^{\mathrm{i}\theta}`` with ``\theta`` from ``\pi`` to ``2\pi``, a
counterclockwise half-turn, which gives half the integral of a full turn,
``\mathrm{i}\pi\tilde G(\omega)``. The two straight parts tend to the principal value:

```math
\operatorname{PV}\!\int_{-\infty}^{\infty}\frac{\tilde G(\xi)}{\xi-\omega}\,\mathrm{d}\xi + \mathrm{i}\pi\,\tilde G(\omega) = 0,
\qquad
\tilde G(\omega) = \frac{\mathrm{i}}{\pi}\operatorname{PV}\!\int_{-\infty}^{\infty}\frac{\tilde G(\xi)}{\xi-\omega}\,\mathrm{d}\xi .
```

This is the formula of Plemelj on the real axis of
[Holomorphic functions](@ref th-holomorphic-functions), section 5. Its real and
imaginary parts are a pair of Hilbert transforms:

```math
B(\omega) = \frac{1}{\pi}\operatorname{PV}\!\int_{-\infty}^{\infty}\frac{A(\xi)}{\xi-\omega}\,\mathrm{d}\xi,
\qquad
A(\omega) = -\frac{1}{\pi}\operatorname{PV}\!\int_{-\infty}^{\infty}\frac{B(\xi)}{\xi-\omega}\,\mathrm{d}\xi .
```

## 4. On the half-axis, without principal values

Only ``\omega\ge0`` is measured. Splitting the integral at ``0`` and changing
``\xi`` into ``-x`` on the negative half,

```math
\begin{aligned}
\int_{-\infty}^{\infty}\frac{\tilde G(\xi)}{\xi-\omega}\,\mathrm{d}\xi
&= \int_0^{\infty}\Bigl(\frac{\tilde G(x)}{x-\omega} - \frac{\tilde G(-x)}{x+\omega}\Bigr)\mathrm{d}x\\
&= \int_0^{\infty}\frac{(x+\omega)\,\tilde G(x) - (x-\omega)\,\tilde G(-x)}{x^2-\omega^2}\,\mathrm{d}x ,
\end{aligned}
```

and the parities, ``\tilde G(-x) = A(x) - \mathrm{i}B(x)``, reduce the numerator to
``2\omega A(x) + 2\mathrm{i}xB(x)``:

```math
\tilde G(\omega) = \frac{2\mathrm{i}}{\pi}\operatorname{PV}\!\int_0^{\infty}\frac{\omega A(x) + \mathrm{i}x B(x)}{x^2-\omega^2}\,\mathrm{d}x .
```

The principal value of ``\int_0^\infty\mathrm{d}x/(x^2-\omega^2)`` is
``\frac{1}{2\omega}\bigl[\ln\bigl|\frac{x-\omega}{x+\omega}\bigr|\bigr]_0^\infty = 0``. The values
at ``\omega`` can therefore be subtracted in the numerators, which become zero at
``x=\omega`` and leave ordinary integrals as soon as ``A`` and ``B`` are
differentiable. Restoring ``G_\infty = A(\infty)``, the instantaneous compliance
``J(0)``, which only shifts ``A``,

```math
\begin{aligned}
B(\omega) &= \frac{2\omega}{\pi}\int_0^{\infty}\frac{A(x)-A(\omega)}{x^2-\omega^2}\,\mathrm{d}x,\\
A(\omega) - A(\infty) &= -\frac{2}{\pi}\int_0^{\infty}\frac{xB(x)-\omega B(\omega)}{x^2-\omega^2}\,\mathrm{d}x .
\end{aligned}
```

The loss ``B`` is known at every frequency once the storage ``A`` is, and
conversely up to ``A(\infty)``. On the Kelvin-Zener solid, the curves are the
exact ``A`` and ``B``, the points their reconstruction by these two integrals:

```@example kk
# the two subtracted relations, ordinary integrals on (0, ∞)
B_from_A(A, ω) = 2ω / π * quadgk(x -> (A(x) - A(ω)) / (x^2 - ω^2), 0, ω, Inf)[1]
A_from_B(B, ω) = -2 / π * quadgk(x -> (x * B(x) - ω * B(ω)) / (x^2 - ω^2), 0, ω, Inf)[1]

model = zener_kelvin(1.0, 2.0, 0.5)              # E = 1, E₁ = 2, τ₁ = 0.5
A(x) = real(carson_creep(model, im * x))
B(x) = imag(carson_creep(model, im * x))
A∞ = 1.0                                         # J(0) = 1/E
ωs, ωk = 10 .^ range(-2, 2; length = 200), 10 .^ range(-1.5, 1.5; length = 9)
plot(ωs, [A.(ωs) -B.(ωs)]; xscale = :log10, lw = 2, label = ["A" "−B"], xlabel = "ω", size = (620, 320))
scatter!(ωk, A∞ .+ A_from_B.(B, ωk); label = "A(∞) + integral of B", color = 1)
scatter!(ωk, -B_from_A.(A, ωk); label = "− integral of A", color = 2, marker = :diamond)
```

## 5. A pole at the origin

A material that flows, a Maxwell or a Burgers body, has a creep function that
grows like ``t/\eta``, hence a term ``1/(\mathrm{i}\eta\omega)`` in ``\tilde G``: a pole on
the real axis, at ``0``. The contour is indented there too (figure of section 3),
and the half-turn below ``0`` adds ``\mathrm{i}\pi`` times the residue of
``\tilde G(\xi)/(\xi-\omega)`` at ``0``, that is ``-\mathrm{i}\pi\operatorname{Res}(\tilde G,0)/\omega``:

```math
\tilde G(\omega) = \frac{\mathrm{i}}{\pi}\operatorname{PV}\!\int_{-\infty}^{\infty}\frac{\tilde G(\xi)}{\xi-\omega}\,\mathrm{d}\xi
+ \frac{\operatorname{Res}(\tilde G,0)}{\omega} .
```

The pole is odd in ``\omega`` and ``G_\infty`` is real, so ``\operatorname{Res}(\tilde G,0)``
is imaginary and the new term sits in ``B`` only. The first subtracted relation
receives ``\operatorname{Im}\operatorname{Res}(\tilde G,0)/\omega``, here
``\operatorname{Res} = 1/(\mathrm{i}\eta)`` and the term ``-1/(\eta\omega)``. The second is
unchanged: a term ``c/x`` of ``B`` cancels in ``xB(x)-\omega B(\omega)``. For the
Burgers body of [`burgers`](@ref), whose creep grows like ``t/\eta_\mathrm{s}``, the
storage alone misses the flow term (open points), and recovers ``B`` once it is
added:

```@example kk
ηs = 2.0
fluid = burgers(1.0, ηs, 0.5, 0.25)              # k_s, η_s, k_p, η_p
Af(x) = real(carson_creep(fluid, im * x))
Bf(x) = imag(carson_creep(fluid, im * x))
plot(ωs, -Bf.(ωs); xscale = :log10, yscale = :log10, lw = 2, label = "−B", xlabel = "ω", size = (620, 320))
plot!(ωs, Af.(ωs); lw = 2, label = "A")
scatter!(ωk, -(B_from_A.(Af, ωk) .- 1 ./ (ηs .* ωk)); label = "− (integral of A − 1/(ηs ω))", color = 1)
scatter!(ωk, -B_from_A.(Af, ωk); label = "− integral of A alone", color = 1, markercolor = :white)
scatter!(ωk, 1.0 .+ A_from_B.(Bf, ωk); label = "A(∞) + integral of B", color = 2, marker = :diamond)
```

## 6. A power law

The compliance ``\tilde G(z) = (\mathrm{i}z)^{n-1}``, ``0<n<1``, is that of a material
whose creep grows like ``t^{1-n}``, the springpot of
[The rheological model library](@ref man-rheological-models). With the
principal power, its cut is where ``\mathrm{i}z`` is real and negative, the upper
imaginary half-axis: ``\tilde G`` is holomorphic in the lower half-plane and tends
to ``0`` at infinity.

![The function (iz)^(n−1): its cut, where iz ≤ 0, is the upper imaginary half-axis; the contour, indented below 0 and closed by C_R, lies in the lower half-plane where the function is holomorphic](../assets/theory/kk_power_cut.svg)

At ``0`` it is singular but integrable: on a half-circle of radius ``\epsilon``
below ``0``, ``\tilde G(\xi)/(\xi-\omega)`` is ``O(\epsilon^{n-1})`` on a length
``\pi\epsilon``, a contribution ``O(\epsilon^n)`` that vanishes, so the relations of
section 4 hold. On the axis, ``\mathrm{i}\omega = \omega\,\mathrm{e}^{\mathrm{i}\pi/2}`` for ``\omega>0``
and

```math
\tilde G(\omega) = \omega^{n-1}\,\mathrm{e}^{\mathrm{i}(n-1)\pi/2}
= \omega^{n-1}\Bigl(\sin\frac{n\pi}{2} - \mathrm{i}\cos\frac{n\pi}{2}\Bigr) .
```

Normalized to the storage ``A(\omega) = \omega^{n-1}``,

```math
B(\omega) = -\cot\Bigl(\frac{n\pi}{2}\Bigr)\,\omega^{n-1} .
```

The first relation of section 4, with ``A(\infty) = 0``, then proves the value of
the integral that it involves, ``x = \omega u``,

```math
\frac{2}{\pi}\operatorname{PV}\!\int_0^{\infty}\frac{u^{n-1}}{u^2-1}\,\mathrm{d}u
= \frac{2}{\pi}\int_0^{\infty}\frac{u^{n-1}-1}{u^2-1}\,\mathrm{d}u = -\cot\frac{n\pi}{2} ,
```

a principal value obtained here without computing it:

```@example kk
n = 0.4
Ap(x) = x^(n - 1)
Bp(x) = -cot(n * π / 2) * x^(n - 1)
(B_rel = maximum(abs(B_from_A(Ap, ω) / Bp(ω) - 1) for ω in ωk),
 A_rel = maximum(abs(A_from_B(Bp, ω) / Ap(ω) - 1) for ω in ωk),
 integral = 2 / π * quadgk(u -> (u^(n - 1) - 1) / (u^2 - 1), 0, 1, Inf)[1] + cot(n * π / 2))
```

**Gain and phase.** The same relations, written for
``\ln\tilde G = \ln|\tilde G| + \mathrm{i}\arg\tilde G``, tie the phase to the gain.
[booij1982](@citet) derive from them the approximation
``\delta\approx(\pi/2)\,\mathrm{d}\ln|M^{*}|/\mathrm{d}\ln\omega`` for the loss angle of the
modulus ``M^{*} = 1/\tilde G``, accurate when the slope of the gain varies slowly
over a decade. For the power law it is exact: ``|M^{*}| = \omega^{1-n}`` has the
slope ``1-n`` and ``\delta = (1-n)\pi/2``.

## Where to go next

[The harmonic oscillator](@ref th-harmonic-oscillator) shows what the loss
and the storage mean for a vibrating system and for a wave, whose dispersion
these relations tie to its attenuation.
