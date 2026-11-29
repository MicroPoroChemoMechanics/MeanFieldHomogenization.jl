# [The harmonic oscillator](@id th-harmonic-oscillator)

!!! info "Before this page"
    Newton's law only. The page gives its physical meaning to the complex
    modulus of [The Laplace-Carson approach](@ref th-lc-complex-modulus), and
    its section 6 is used by [Squirt flow in a cracked rock](@ref app-squirt-dispersion).

The vocabulary of vibrations, gain, phase, loss factor, resonance and
attenuation, is introduced on the simplest system that has it, a mass on a
spring, first without then with damping. The damping is viscous, then
hysteretic, which is the case of a viscoelastic spring; the last section
carries the same quantities over to a wave.

![A mass m attached to a fixed wall by a spring of stiffness k and a dashpot of viscosity c, driven by a force f(t); its displacement x(t) is counted from the equilibrium position](../assets/theory/oscillator.svg)

## 1. Without damping

A mass ``m`` attached to a spring of stiffness ``k`` and driven by a force
``f(t)`` moves according to

```math
m\,\ddot x + k\,x = f(t) .
```

**Free motion.** For ``f = 0`` the solutions are
``x = X\cos(\omega_0 t + \varphi)`` with the natural angular frequency
``\omega_0 = \sqrt{k/m}``. Multiplying the equation by ``\dot x`` shows that the energy

```math
E = \tfrac12\,m\,\dot x^2 + \tfrac12\,k\,x^2,
\qquad
\dot E = \dot x\,(m\,\ddot x + k\,x) = 0 ,
```

is conserved: it passes from the spring to the mass and back twice per period.

**Forced motion.** Under ``f = F\cos\omega t``, the function ``x = X\cos\omega t``
is a solution when ``(k - m\omega^2)\,X = F``. With ``r = \omega/\omega_0``,

```math
\frac{X}{F/k} = \frac{1}{1 - r^2} ,
```

positive below ``\omega_0``, where the mass follows the force, and negative above,
where it moves against it. At ``r = 1`` no bounded solution exists: substituting
``x = a\,t\sin\omega_0 t`` gives ``2m\,a\,\omega_0 = F``, an amplitude growing
linearly in time. This is resonance, and only damping can bound it. Started at
rest, ``x(0)=\dot x(0)=0``, the motion is
``x = \frac{F}{k}\,\frac{\cos\omega t-\cos\omega_0 t}{1-r^2}``: near ``\omega_0`` the two
cosines beat, with an envelope of period ``2\pi/|\omega_0-\omega|``, and at ``r=1``
the limit is ``x = \frac{F}{2k}\,\omega_0 t\sin\omega_0 t``.

```@example oscillator
using Plots
ω₀ = 1.0
t = range(0, 120; length = 3000)
beat(r, t) = (cos(r * ω₀ * t) - cos(ω₀ * t)) / (1 - r^2)     # x k / F, from rest
plot(t, [beat.(0.9, t) beat.(0.95, t) ω₀ .* t .* sin.(ω₀ .* t) ./ 2]; lw = [1.2 1.2 1.6],
    label = ["r = 0.9" "r = 0.95" "r = 1"], xlabel = "ω₀ t", ylabel = "k x / F", size = (720, 300),
    left_margin = 3Plots.mm, bottom_margin = 3Plots.mm, legend = :bottomleft)
```

## 2. Viscous damping: free motion

A dashpot of viscosity ``c`` in parallel with the spring adds the force
``-c\,\dot x``:

```math
m\,\ddot x + c\,\dot x + k\,x = f(t),
\qquad
\xi = \frac{c}{2\,m\,\omega_0} = \frac{c}{2\sqrt{km}} ,
```

``\xi`` being the damping ratio. The energy now decreases,
``\dot E = -c\,\dot x^2 \le 0``. For ``f=0``, ``x = \mathrm e^{st}`` is a solution when
``s^2 + 2\xi\omega_0 s + \omega_0^2 = 0``, that is
``s = \omega_0\bigl(-\xi \pm \sqrt{\xi^2 - 1}\bigr)``. Three regimes follow:

- ``\xi > 1``, two negative real roots: the mass returns to equilibrium without
  oscillating;
- ``\xi = 1``, a double root: ``x = (a + b\,t)\,\mathrm e^{-\omega_0 t}``, the fastest
  return without oscillation;
- ``\xi < 1``, two complex roots: the motion oscillates in a decaying envelope,

```math
x = X\,\mathrm e^{-\xi\omega_0 t}\cos(\omega_d t + \varphi),
\qquad
\omega_d = \omega_0\sqrt{1-\xi^2} .
```

Two successive maxima, a period ``2\pi/\omega_d`` apart, are in the ratio
``\mathrm e^{2\pi\xi\omega_0/\omega_d}``; its logarithm, the logarithmic decrement,
measures the damping on a free test:

```math
\Lambda = \ln\frac{x_n}{x_{n+1}} = \frac{2\pi\,\xi}{\sqrt{1-\xi^2}} \approx 2\pi\,\xi .
```

```@example oscillator
t = range(0, 20; length = 600)
function free(ξ, t)                       # x(0) = 1, ẋ(0) = 0
    ξ < 1 && return (ωd = ω₀ * sqrt(1 - ξ^2); exp(-ξ * ω₀ * t) * (cos(ωd * t) + ξ * ω₀ / ωd * sin(ωd * t)))
    ξ == 1 && return (1 + ω₀ * t) * exp(-ω₀ * t)
    s₁, s₂ = ω₀ * (-ξ + sqrt(ξ^2 - 1)), ω₀ * (-ξ - sqrt(ξ^2 - 1))
    return (s₂ * exp(s₁ * t) - s₁ * exp(s₂ * t)) / (s₂ - s₁)
end
plot(t, [free.(0.1, t) free.(1.0, t) free.(2.0, t)]; lw = 2, label = ["ξ = 0.1" "ξ = 1" "ξ = 2"],
    xlabel = "ω₀ t", ylabel = "x / x(0)", size = (700, 300), left_margin = 3Plots.mm, bottom_margin = 3Plots.mm)
envelope = exp.(-0.1 * ω₀ .* t) ./ sqrt(1 - 0.1^2)        # amplitude of the ξ = 0.1 motion
plot!(t, [envelope -envelope]; ls = :dash, color = :gray, label = ["envelope" ""])
```

The ratio of two successive maxima of the curve ``\xi = 0.1`` gives back the
damping ratio through ``\Lambda``:

```@example oscillator
ωd = ω₀ * sqrt(1 - 0.1^2)
peaks = [free(0.1, 2π * j / ωd) for j in 0:3]              # x is extreme at multiples of 2π/ωd
Λ = log(peaks[1] / peaks[2])
(Λ = Λ, ξ_from_Λ = Λ / sqrt(4π^2 + Λ^2))
```

## 3. Forced motion: gain and phase

Under a harmonic force, the free solution decays and the motion becomes
harmonic at the frequency of the force. Writing ``f = \operatorname{Re}(F\,\mathrm e^{\mathrm i\omega t})``
and ``x = \operatorname{Re}(X\,\mathrm e^{\mathrm i\omega t})``, the equation becomes algebraic,
``(k - m\omega^2 + \mathrm ic\omega)\,X = F``, and the complex amplitude is the force
times the transfer function

```math
H(\omega) = \frac{X}{F} = \frac{1}{k - m\omega^2 + \mathrm i\,c\,\omega}
= \frac{1}{k}\,\frac{1}{1 - r^2 + 2\mathrm i\,\xi r} .
```

Its modulus is the **gain** and its argument the **phase**:
``x = |H|\,F\cos(\omega t - \phi)``, the displacement lagging behind the force by

```math
k\,|H| = \frac{1}{\sqrt{(1-r^2)^2 + (2\xi r)^2}},
\qquad
\phi = \arg\bigl(1 - r^2 + 2\mathrm i\,\xi r\bigr) \in [0, \pi] .
```

The Bode diagram draws ``\log|H|`` and ``\phi`` against ``\log\omega``. Below resonance the
gain is ``1/k`` and the phase ``0``: the spring alone answers. Far above, the gain
decreases as ``1/(m\omega^2)``, a slope of ``-2`` decades per decade, and the phase
tends to ``\pi``: the inertia alone answers. At ``r = 1`` the phase is ``\pi/2``
whatever ``\xi``, and the gain ``1/(2\xi k)``. The gain is largest at
``r = \sqrt{1-2\xi^2}`` when ``\xi < 1/\sqrt2``, where
``k|H| = 1/\bigl(2\xi\sqrt{1-\xi^2}\bigr)``.

```@example oscillator
r = 10 .^ range(-1, 1; length = 400)
H(r, ξ) = 1 / (1 - r^2 + 2im * ξ * r)
p1 = plot(; xscale = :log10, yscale = :log10, ylabel = "gain k|H|", legend = :bottomleft, yticks = 10.0 .^ (-2:1))
p2 = plot(; xscale = :log10, xlabel = "ω / ω₀", ylabel = "phase φ (rad)", yticks = ([0, π / 2, π], ["0", "π/2", "π"]), legend = false)
for ξ in (0.05, 0.2, 0.5, 1.0)
    plot!(p1, r, abs.(H.(r, ξ)); lw = 2, label = "ξ = $ξ")
    plot!(p2, r, -angle.(H.(r, ξ)); lw = 2)
end
plot(p1, p2; layout = (2, 1), size = (620, 520), left_margin = 4Plots.mm)
```

## 4. Energy per cycle and quality factor

In the harmonic regime the force supplies, over a period, the energy the
dashpot dissipates. With ``x = |X|\cos(\omega t-\phi)``,

```math
\Delta W = \oint c\,\dot x\,\mathrm dx = c\int_0^{2\pi/\omega}\dot x^2\,\mathrm dt = \pi\,c\,\omega\,|X|^2 ,
```

while the spring stores at most ``W = \frac12 k|X|^2``. Their ratio, the loss
factor,

```math
\frac{\Delta W}{2\pi W} = \frac{c\,\omega}{k} = 2\,\xi\,r ,
```

is the area of the loop that the force of the spring and dashpot,
``kx + c\dot x``, draws against ``x``, an ellipse, divided by ``2\pi W``. At resonance it
is ``2\xi``, and its inverse is the **quality factor** ``Q = 1/(2\xi)``. It also
measures the sharpness of the peak: the squared gain falls to half its maximum
where ``(1-r^2)^2 = (2\xi r)^2``, that is ``r \approx 1 \pm \xi`` for small ``\xi``, a
half-power bandwidth

```math
\frac{\Delta\omega}{\omega_0} \approx 2\,\xi = \frac{1}{Q} .
```

```@example oscillator
ξ, r = 0.2, 0.8
X = H(r, ξ)                                 # k = 1, F = 1
θ = range(0, 2π; length = 1000)
x = real.(X .* exp.(im .* θ))
force = x .+ 2ξ * r .* real.(im .* X .* exp.(im .* θ))   # k x + c ẋ with c ω / k = 2ξr
plot(x, force; lw = 2, label = "k x + c ẋ", aspect_ratio = :equal, xlabel = "x", size = (420, 380), legend = :topleft)
plot!(x, x; ls = :dash, color = :gray, label = "k x, the spring alone")
```

The area of the loop, by the shoelace formula, is the energy per cycle:

```@example oscillator
loop = abs(sum(x[i] * force[i + 1] - x[i + 1] * force[i] for i in 1:(length(x) - 1))) / 2
(loop_area = loop, π_c_ω_X² = π * 2ξ * r * abs2(X))
```

## 5. Hysteretic damping: a complex stiffness

Measured on many materials, the energy lost per cycle hardly depends on the
frequency, which a dashpot cannot reproduce since its ``\Delta W`` grows with
``\omega``. The **hysteretic** oscillator replaces ``k + \mathrm ic\omega`` by a complex
stiffness ``k(1 + \mathrm i\eta)``:

```math
H(\omega) = \frac{1}{k(1+\mathrm i\eta) - m\omega^2},
\qquad
\Delta W = \pi\,k\,\eta\,|X|^2,
\qquad
\frac{\Delta W}{2\pi W} = \eta .
```

The loss factor is ``\eta`` at every frequency, and near resonance the
oscillator behaves as a viscous one with ``2\xi = \eta``. The half-power points
now follow exactly from ``(1-r^2)^2 = \eta^2``, ``r^2 = 1 \pm \eta``:

```math
\frac{\Delta\omega}{\omega_0} = \sqrt{1+\eta} - \sqrt{1-\eta} = \eta + O(\eta^3) .
```

A bar of length ``L`` and section ``S`` made of a viscoelastic material is such a
spring, with the complex stiffness ``(S/L)\,M^{*}(\omega)``, ``M^{*} = M' + \mathrm iM''``
being the complex modulus of [section 5 of The Laplace-Carson approach](@ref th-lc-complex-modulus):
its loss factor is ``\eta = \tan\delta = M''/M'``, now a function of the frequency.
A loss peak placed at the resonance damps the vibration most, which is how
damping materials are chosen.

```@example oscillator
r = range(0.5, 1.5; length = 600)
p = plot(; xlabel = "ω / ω₀", ylabel = "gain k|H|", legend = :topright, size = (620, 340))
for η in (0.02, 0.05, 0.1)
    plot!(p, r, [1 / abs(1 + im * η - ρ^2) for ρ in r]; lw = 2, label = "η = $η")
end
p
```

## 6. The attenuation of a wave

In a bar of density ``\rho`` and complex modulus ``M^{*}``, a harmonic displacement
``u = \operatorname{Re}\bigl(U\,\mathrm e^{\mathrm i(\omega t - \kappa x)}\bigr)`` solves
``\rho\,\partial^2u/\partial t^2 = M^{*}\,\partial^2u/\partial x^2`` when

```math
\kappa^2 = \frac{\rho\,\omega^2}{M^{*}},
\qquad
\kappa = \kappa' - \mathrm i\,\alpha ,
```

the root with ``\alpha > 0`` decaying along ``+x``: the wave travels at the phase
velocity ``V = \omega/\kappa'`` and its amplitude decreases as ``\mathrm e^{-\alpha x}``.
For a small loss, ``M^{*} = M'(1 + \mathrm i\tan\delta)`` and
``\kappa = \omega\sqrt{\rho/M'}\,(1+\mathrm i\tan\delta)^{-1/2} \approx \omega\sqrt{\rho/M'}\,(1 - \tfrac{\mathrm i}{2}\tan\delta)``,
hence

```math
V \approx \sqrt{M'/\rho},
\qquad
\alpha \approx \frac{\omega\,\tan\delta}{2\,V} = \frac{\omega}{2\,V\,Q},
\qquad
\alpha\,\lambda \approx \pi\,\tan\delta ,
```

``\lambda = 2\pi V/\omega`` being the wavelength: the amplitude is divided by
``\mathrm e^{\pi\tan\delta}`` over each wavelength. Seismology writes the loss factor
``Q^{-1}``. Since ``M^{*}`` depends on the frequency, so does the velocity: a
material that dissipates also disperses, a consequence of causality made
explicit by the relations of
[Kramers and Kronig](@ref th-kramers-kronig).
For the standard linear solid both effects concentrate around the relaxation
frequency:

```@example oscillator
using MeanFieldHomogenization
ρ, E∞, E₁, τ = 1.0, 1.0, 0.5, 1.0
model = zener_maxwell(E∞, E₁, τ)
ωs = 10 .^ range(-2, 2; length = 300)
κ(ω) = ω * sqrt(ρ / complex_modulus(model, ω))     # principal root: Re κ > 0, Im κ < 0
V = [ω / real(κ(ω)) for ω in ωs]
α_exact = [-imag(κ(ω)) for ω in ωs]
α_small = [ω * loss_factor(model, ω) / (2 * v) for (ω, v) in zip(ωs, V)]
p1 = plot(ωs, V ./ sqrt(E∞ / ρ); xscale = :log10, lw = 2, label = "", xlabel = "ω τ", ylabel = "V / √(E∞/ρ)")
p2 = plot(ωs, α_exact ./ ωs; xscale = :log10, lw = 2, label = "exact", xlabel = "ω τ", ylabel = "α / ω")
plot!(p2, ωs, α_small ./ ωs; ls = :dash, lw = 2, label = "ω tan δ / (2V)")
plot(p1, p2; layout = (1, 2), size = (820, 320), left_margin = 4Plots.mm, bottom_margin = 4Plots.mm)
```

A snapshot of the wave at ``\omega\tau = 1``, near the largest loss, shows
the amplitude decaying as ``\mathrm e^{-\alpha x}`` over a few wavelengths:

```@example oscillator
k₁ = κ(1.0)
xs = range(0, 4 * 2π / real(k₁); length = 800)
plot(xs, real.(exp.(-im .* k₁ .* xs)); lw = 2, label = "u(x, 0)", xlabel = "x", size = (720, 280),
    left_margin = 3Plots.mm, bottom_margin = 3Plots.mm)
plot!(xs, [exp.(imag(k₁) .* xs) -exp.(imag(k₁) .* xs)]; ls = :dash, color = :gray, label = ["e^(−αx)" ""])
```

The velocity rises from ``\sqrt{E_\infty/\rho}`` to ``\sqrt{(E_\infty+E_1)/\rho}`` across
the relaxation, and the attenuation per unit frequency peaks there. In three
dimensions the same steps apply to the P and S waves, with the complex moduli
``\lambda^{*} + 2\mu^{*}`` and ``\mu^{*}``: this is how
[Squirt flow in a cracked rock](@ref app-squirt-dispersion) turns the complex
stiffness of a cracked saturated rock into dispersion and attenuation.

## Where to go next

[The Laplace-Carson approach](@ref th-lc-complex-modulus) defines the complex
modulus of a material from its relaxation function, and
[Causality and the relations of Kramers and Kronig](@ref th-kramers-kronig)
proves why its storage and loss cannot be chosen independently;
[Squirt flow in a cracked rock](@ref app-squirt-dispersion) applies section 6
to a rock whose fluid moves between cracks. The last appendix,
[Papkovich–Neuber in aging linear viscoelasticity](@ref th-papkovich-neuber-alv),
returns to viscoelastic solids that age, which have no complex modulus.
