# [The harmonic regime: complex moduli, attenuation and causality](@id th-harmonic-regime)

!!! info "Before this page"
    [The Laplace-Carson approach](@ref th-laplace-carson), whose transform
    gives the complex modulus, and, for the last section,
    [Holomorphic functions](@ref th-holomorphic-functions), section 5, for the
    Cauchy integral along the real axis.

A material that does not age, loaded harmonically, answers harmonically. This
page says what the complex modulus of such a material measures, how the energy
it dissipates is read on it, what it does to a wave and to an oscillator, and
why its real and imaginary parts cannot be chosen independently. It serves the
pages that compute dispersion and attenuation, such as
[Squirt flow in a cracked rock](@ref app-squirt-dispersion).

## 1. The complex modulus

Let a non-aging material carry the relaxation function ``R(t)``, so that the
stress under a strain history ``\varepsilon`` is
``\sigma(t)=\int_{-\infty}^{t}R(t-t')\,\dot\varepsilon(t')\,\mathrm dt'``, one
component of the tensor relation, or a modulus ``M`` for one of its
eigenmodes. Under the strain
``\varepsilon(t)=\varepsilon_0\,\mathrm e^{\mathrm i\omega t}``, the change of
variable ``s=t-t'`` gives

```math
\sigma(t)=M^*(\omega)\,\varepsilon_0\,\mathrm e^{\mathrm i\omega t},
\qquad
M^*(\omega)=\mathrm i\omega\int_0^{\infty}R(s)\,\mathrm e^{-\mathrm i\omega s}\,\mathrm ds ,
```

the transform of [Laplace and Carson](@ref th-laplace-carson) taken at
``p=\mathrm i\omega``. The modulus is complex,
``M^*=M'+\mathrm i M''``: ``M'`` is the storage modulus, ``M''`` the loss
modulus. With this time dependence ``\mathrm e^{\mathrm i\omega t}``, the one of
the package, ``M''\ge 0`` for a dissipative material. The compliance is
``J^*(\omega)=1/M^*(\omega)``, the transform of the creep function.

## 2. Gain and phase

Write ``M^*=\lvert M^*\rvert\,\mathrm e^{\mathrm i\delta}``. The physical
strain ``\varepsilon_0\cos\omega t`` produces the stress
``\lvert M^*\rvert\,\varepsilon_0\cos(\omega t+\delta)``: the gain
``\lvert M^*\rvert`` is the ratio of the amplitudes, and the stress leads the
strain by the phase ``\delta``, the loss angle, with

```math
\tan\delta=\frac{M''}{M'} .
```

![A harmonic strain and the stress it produces: the stress has the amplitude |M*| times that of the strain and leads it by the angle δ; in the plane (ε, σ) the cycle is an ellipse whose area is the energy dissipated](../assets/theory/harmonic_cycle.svg)

## 3. Energy per cycle and quality factor

Over a cycle, the work of the stress is
``\oint\sigma\,\mathrm d\varepsilon=\int_0^{2\pi/\omega}\sigma\,\dot\varepsilon\,\mathrm dt``.
With ``\varepsilon=\varepsilon_0\cos\omega t`` and
``\sigma=\varepsilon_0(M'\cos\omega t-M''\sin\omega t)``, the term in ``M'``
averages to zero and

```math
\Delta W=\oint\sigma\,\mathrm d\varepsilon=\pi\,M''\,\varepsilon_0^2 ,
```

the area of the ellipse of the figure. The part of the stress in phase with the
strain stores at most ``W=\frac12M'\varepsilon_0^2``. The inverse quality factor
is the energy dissipated per radian over the energy stored,

```math
Q^{-1}=\frac{\Delta W}{2\pi W}=\frac{M''}{M'}=\tan\delta .
```

## 4. A plane wave

In a medium of density ``\rho`` whose modulus for a given wave is ``M^*``, the
equation of motion ``\rho\,\partial_{tt}u=M^*\,\partial_{xx}u`` has the
solutions ``u=u_0\,\mathrm e^{\mathrm i(\omega t-kx)}`` with the complex
wavenumber

```math
k=\omega\sqrt{\frac{\rho}{M^*}}=\frac{\omega}{V}-\mathrm i\,\alpha ,
\qquad
V=\frac{1}{\operatorname{Re}\sqrt{\rho/M^*}},
\qquad
\alpha=-\omega\operatorname{Im}\sqrt{\frac{\rho}{M^*}} ,
```

the square root taken with a positive real part. ``V`` is the phase velocity
and ``\alpha`` the attenuation coefficient: the amplitude decays as
``\mathrm e^{-\alpha x}``. Both are exact. For a small loss,
``\sqrt{\rho/M^*}\simeq\sqrt{\rho/M'}\,\bigl(1-\frac{\mathrm i}{2}\,Q^{-1}\bigr)``, so that

```math
V\simeq\sqrt{\frac{M'}{\rho}},
\qquad
\alpha\simeq\frac{\omega}{2V}\,Q^{-1} ,
```

the amplitude losing the fraction ``\pi Q^{-1}`` per wavelength. For a tensor
``\mathbb C^*``, the moduli are the eigenvalues of the complex acoustic tensor,
and the [plane waves](@extref TensND man-plane-waves) of TensND accept complex
stiffnesses.

## 5. A single relaxation

The solid of Zener, a spring ``M_\infty`` in parallel with a spring
``M_0-M_\infty`` in series with a dashpot, has the relaxation function
``M_\infty+(M_0-M_\infty)\,\mathrm e^{-t/\tau}`` and the complex modulus
``M^*=M_\infty+(M_0-M_\infty)\,\mathrm i\omega\tau/(1+\mathrm i\omega\tau)``. Here
``M_0`` is the modulus at high frequency (unrelaxed) and ``M_\infty`` at low
frequency (relaxed). With ``x=\omega\tau``,

```math
M'=\frac{M_\infty+M_0\,x^2}{1+x^2},
\qquad
M''=\frac{(M_0-M_\infty)\,x}{1+x^2},
\qquad
Q^{-1}=\frac{(M_0-M_\infty)\,x}{M_\infty+M_0\,x^2} .
```

The storage modulus rises from ``M_\infty`` to ``M_0``: the velocity disperses.
The attenuation peaks where ``M_\infty+M_0x^2`` is twice ``M_0x^2``, at
``x=\sqrt{M_\infty/M_0}``, and its peak is

```math
Q^{-1}_{\max}=\frac{M_0-M_\infty}{2\sqrt{M_0\,M_\infty}} :
```

the larger the dispersion, the larger the attenuation. A Cole–Cole law,
[`FractionalZener`](@ref) of order ``\alpha<1``, spreads the same transition
over more decades with a lower peak:

```@example harmonic
using MeanFieldHomogenization, Plots
M₀, M∞ = 10.0, 4.0                                  # unrelaxed and relaxed moduli
ωτ = 10 .^ range(-3, 3; length = 241)
modulus(α) = [carson_relaxation(FractionalZener(M∞, M₀, 1.0, α), im * x) for x in ωτ]
p1 = plot(; xscale = :log10, xlabel = "ωτ", ylabel = "modulus", legend = :topleft)
p2 = plot(; xscale = :log10, xlabel = "ωτ", ylabel = "Q⁻¹", legend = :topright, ylims = (0, 0.8))
for α in (1.0, 0.6)
    M = modulus(α)
    plot!(p1, ωτ, [real.(M) imag.(M)]; lw = 2, label = ["M′, α = $α" "M″, α = $α"])
    plot!(p2, ωτ, imag.(M) ./ real.(M); lw = 2, label = "α = $α")
end
hline!(p2, [(M₀ - M∞) / (2sqrt(M₀ * M∞))]; ls = :dash, color = :gray, label = "peak of the Zener solid")
plot(p1, p2; layout = (1, 2), size = (820, 320), left_margin = 4Plots.mm, bottom_margin = 4Plots.mm)
```

## 6. Resonance

A mass ``m`` held by a spring of complex stiffness ``K^*=K'+\mathrm iK''`` and
driven by the force ``F_0\,\mathrm e^{\mathrm i\omega t}`` moves as
``u_0\,\mathrm e^{\mathrm i\omega t}`` with

```math
\frac{u_0}{F_0}=H(\omega)=\frac{1}{K^*-m\omega^2},
\qquad
\lvert H\rvert^2=\frac{1}{(K'-m\omega^2)^2+K''^2} .
```

The gain ``\lvert H\rvert`` peaks near ``\omega_0=\sqrt{K'/m}``, at
``1/K''``: the loss alone bounds the resonance. For a loss factor
``\eta=K''/K'`` independent of the frequency, ``\lvert H\rvert^2`` falls to half
its peak where ``(K'-m\omega^2)^2=K''^2``, that is
``\omega^2=\omega_0^2(1\pm\eta)``, and the relative width of the peak is

```math
\frac{\Delta\omega}{\omega_0}=\sqrt{1+\eta}-\sqrt{1-\eta}\simeq\eta=Q^{-1} :
```

a resonance measures the attenuation by its width, and the phase of ``H`` turns
by ``\pi`` across it.

```@example harmonic
ω₀ = 1.0
ωs = range(0.5, 1.5; length = 401)
p = plot(; xlabel = "ω/ω₀", ylabel = "|H| K′", legend = :topright)
for η in (0.02, 0.05, 0.1)
    H = [1 / (ω₀^2 * (1 + im * η) - ω^2) for ω in ωs]
    plot!(p, ωs, abs.(H); lw = 2, label = "η = $η")
end
p
```

## 7. Causality: the relations of Kramers and Kronig

A response cannot precede its cause: the creep function vanishes before the
loading. This forces a link between the storage and the loss moduli. Write
``z`` for a complex frequency and consider the transform
``J^*(z)=\mathrm iz\int_0^\infty J(s)\,\mathrm e^{-\mathrm izs}\,\mathrm ds``. For
``\operatorname{Im}z<0`` the factor ``\mathrm e^{-\mathrm izs}`` decays with ``s``:
the integral converges and ``J^*`` is holomorphic in the lower half-plane. The
solid of section 5, for instance, has
``J^*=(1+\mathrm iz\tau)/(M_\infty+\mathrm iM_0z\tau)``, whose single pole
``z=\mathrm i/\tau_c``, ``\tau_c=M_0\tau/M_\infty`` the retardation time, lies in
the upper half-plane. Conversely, if ``J^*-J_\infty`` is holomorphic in the
lower half-plane and tends to zero at infinity, ``J_\infty`` being the limit at
high frequency (the instantaneous compliance), its inverse Fourier transform,
the rate of the creep function after its jump at the loading, vanishes for
``t<0``: closing the real axis by a half-circle in the lower half-plane, where
``\mathrm e^{\mathrm i\omega t}`` decays for ``t<0``, Cauchy's theorem gives zero
and the lemma of Jordan the vanishing of the arc.

**The pair.** The Cauchy integral along the real axis
([Holomorphic functions](@ref th-holomorphic-functions), section 5) applies to
``f=J^*-J_\infty``: its real and imaginary parts are Hilbert transforms of each
other. Since the creep function is real, ``J'`` is even in ``\omega`` and ``J''``
odd; pairing ``\omega'`` with ``-\omega'``,

```math
J'(\omega)-J_\infty=-\frac{2}{\pi}\,\mathrm{PV}\!\int_0^\infty\frac{\omega'\,J''(\omega')}{\omega'^2-\omega^2}\,\mathrm d\omega',
\qquad
J''(\omega)=\frac{2\omega}{\pi}\,\mathrm{PV}\!\int_0^\infty\frac{J'(\omega')-J_\infty}{\omega'^2-\omega^2}\,\mathrm d\omega' .
```

The relaxation function is causal as well, so that ``M^*-M_0`` is holomorphic
in the lower half-plane by the same argument, ``M_0`` being its limit at high
frequency, and satisfies the same pair. Subtracting ``J'(\omega)`` under the second integral, whose
principal value of ``1/(\omega'^2-\omega^2)`` over ``(0,\infty)`` is zero, turns
it into an ordinary integral, the form of [booij1982](@citet), equation (1).
For a liquid, whose compliance has a pole ``1/(\mathrm i\omega\eta_0)`` at zero,
the pair holds for ``J^*`` minus that pole; [booij1982](@citet) treat the same
case by dividing the modulus by ``\mathrm i\omega\eta_0``, equations (21)–(25).

**Gain and phase.** ``M^*`` has no zero in the lower half-plane, since
``1/M^*=J^*`` is holomorphic there. If its limits at low and high frequencies are
finite and nonzero, ``\ln M^*=\ln\lvert M^*\rvert+\mathrm i\delta``
is holomorphic there too, and the same pair links the logarithm of the gain and
the phase ([booij1982](@citet), equations (6)–(8)). Its local form, exact for a
power law and accurate when the slope of ``\ln\lvert M^*\rvert`` against
``\ln\omega`` varies slowly,

```math
\delta(\omega)\simeq\frac{\pi}{2}\,\frac{\mathrm d\ln\lvert M^*\rvert}{\mathrm d\ln\omega}
```

([booij1982](@citet), equation (34)), reads a phase on a measured gain; the
analogous ``M''\simeq\frac\pi2\,\mathrm dM'/\mathrm d\ln\omega``, their equations
(12) and (32), holds when the slope of ``M'`` against ``\ln\omega`` varies
slowly. On the power law below, the rule on the phase is exact while the one on
``M''`` is only approximate.

**A power law.** The law of Jonscher, ``J'(\omega)=\omega^{n-1}`` with
``0<n<1``, is a test of the pair that is exact. The function
``J^*(z)=(\mathrm iz)^{n-1}/\sin(n\pi/2)``, on the principal branch, is
holomorphic in the lower half-plane and tends to zero at infinity, with an
integrable singularity at zero. On the real axis it is
``\omega^{n-1}\,(1-\mathrm i\cot(n\pi/2))``: the pair gives
``J''=-\cot(n\pi/2)\,\omega^{n-1}``. The second relation, computed by quadrature,
returns it, and the creep function
``J(t)=t^{1-n}/(\Gamma(2-n)\sin(n\pi/2))`` is causal:

```@example harmonic
using QuadGK
n, ω = 0.4, 1.7
J′(x) = x^(n - 1)
# 2ω/π ∫₀^∞ (J′(x) − J′(ω))/(x² − ω²) dx: the subtracted form, an ordinary integral
J″ = 2ω / π * quadgk(x -> (J′(x) - J′(ω)) / (x^2 - ω^2), 0, ω, Inf)[1]
J″ - (-cot(n * π / 2) * ω^(n - 1))
```

The same quadrature on the Zener solid of section 5 recovers its loss modulus
from its storage modulus:

```@example harmonic
M(x) = carson_relaxation(FractionalZener(M∞, M₀, 1.0, 1.0), im * x)
M″ = 2ω / π * quadgk(x -> (real(M(x)) - real(M(ω))) / (x^2 - ω^2), 0, ω, Inf)[1]
M″ - imag(M(ω))
```

With the time dependence ``\mathrm e^{\mathrm i\omega t}``, the pair gives
``M''\ge0`` for a modulus and ``J''\le0`` for a compliance, as the two checks
above show.

## Where to go next

The next page, [Aging linear Volterra behavior](@ref th-viscoelasticity),
leaves the harmonic regime for materials that age, where no transform applies.
The dispersion and attenuation of a cracked rock saturated with a fluid are
computed in [Squirt flow in a cracked rock](@ref app-squirt-dispersion), and the
frequency domain is compared with the time domain in
[Frequency or time?](@ref tut-freq-vs-time).
