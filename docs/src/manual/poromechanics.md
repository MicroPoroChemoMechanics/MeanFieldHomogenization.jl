# [Poromechanics](@id manual-poromechanics)

!!! info "Before this page"
    [Homogenization schemes](@ref man-schemes), which produces the drained
    stiffness every formula below starts from, and [Cracks](@ref man-cracks)
    for the crack family of the second example.

Once a scheme has produced a **drained** stiffness ``\mathbb{C}^{\mathrm{hom}}``, the
poroelastic law of a saturated medium is closed *without any further
homogenization*: for a solid phase with uniform elastic properties
``\mathbb{C}_{\mathrm{s}}`` (compliance ``\mathbb{S}_{\mathrm{s}} = \mathbb{C}_{\mathrm{s}}^{-1}``),

```math
\boldsymbol{B} = \boldsymbol{1} : \left(\mathbb{I} - \mathbb{S}_{\mathrm{s}} : \mathbb{C}^{\mathrm{hom}}\right),
\qquad
\frac{1}{M} = \boldsymbol{1} : \mathbb{S}_{\mathrm{s}} : \left(\boldsymbol{B} - \varphi\,\boldsymbol{1}\right),
```

the **Biot tensor** and **Biot modulus** [coussy2004](@cite) — ``\boldsymbol{B}``
here, and nowhere else in this documentation, denotes the Biot tensor rather
than a [crack opening displacement](@ref th-cod-tensors). They enter the constitutive
law as

```math
\dot{\boldsymbol{\Sigma}} = \mathbb{C}^{\mathrm{hom}} : \dot{\boldsymbol{E}} - \dot{p}\,\boldsymbol{B},
\qquad
\dot{\varphi} = \boldsymbol{B} : \dot{\boldsymbol{E}} + \frac{\dot{p}}{M} .
```

``\boldsymbol{B}`` is generally **anisotropic** even for an isotropic solid, because
the pore space need not be isotropic.

```@example poro
using MeanFieldHomogenization, TensND

k_s, μ_s, φ = 20.0, 12.0, 0.2
C_s = TensISO{3}(3k_s, 2μ_s)

rve = RVE()
add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
add_phase!(rve, :P, Ellipsoid(1.0), Dict(:C => TensISO{3}(1.0e-9, 1.0e-9));
           fraction = φ)

par = poroelastic_parameters(homogenize(rve, MoriTanaka()), C_s, φ)
(b = par.B[1, 1], invM = par.inverse_modulus, M = par.modulus)
```

Spherical pores give ``\boldsymbol{B} = b\,\boldsymbol{1}`` with the familiar
``b = 1 - k^{\mathrm{hom}}/k_s``. Aligned cracks do not:

```@example poro
rve_c = RVE()
add_phase!(rve_c, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
add_phase!(rve_c, :CR, PennyCrack(1.0), Dict(:C => C_s); density = 0.08)

B = biot_tensor(homogenize(rve_c, MoriTanaka()), C_s)
(B₁₁ = B[1, 1], B₃₃ = B[3, 3])       # normal to the cracks is e₃
```

## Several solid phases

The formula for ``\boldsymbol{B}`` rests on a single solid phase. With several,
the Biot tensor follows from [Levin's theorem](@ref th-levin): the pore pressure
is the prestress ``-p\,\boldsymbol{1}`` of the pores, and of the cracks it fills,
so that ``\boldsymbol{B} = \sum_{\mathrm{pores}} f_p\,\boldsymbol{1}:\mathbb{A}_p +
\sum_{\mathrm{cracks}} \varepsilon_c\,\boldsymbol{1}:\mathbb{A}_c``, with the
concentration tensors of the scheme ([Concentration tensors of the phases](@ref man-concentration-tensors)).
Stiff grains are added to the porous solid above:

```@example poro
rve_g = RVE()
add_phase!(rve_g, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
add_phase!(rve_g, :G, Ellipsoid(1.0), Dict(:C => TensISO{3}(3 * 60.0, 2 * 40.0));
           fraction = 0.3)
add_phase!(rve_g, :P, Ellipsoid(1.0), Dict(:C => TensISO{3}(1.0e-9, 1.0e-9));
           fraction = φ)

ct = concentration_tensors(rve_g, MoriTanaka(:M), :C)
𝟏 = TensISO{3}(1.0)
B_g = -levin_preflux(ct, Dict(:P => -𝟏))
(B₁₁ = B_g[1, 1], one_solid_formula = biot_tensor(ct.effective, C_s)[1, 1])
```

The second number applies the single-solid formula as if the matrix were the only
solid; it is not the Biot coefficient of this material.

!!! warning "The fluid is assumed incompressible"
    ``1/M`` above holds for ``k_f = \infty``. A compressible fluid adds a
    storage term ``\varphi/k_f``. The distinction is not cosmetic: with an
    incompressible fluid and compressible grains the Skempton coefficient
    **exceeds one**, because the pore volume is held fixed while the grains
    themselves compress.

## Effective stresses

Two different measures, easy to confuse:

| | | drives |
|:--|:--|:--|
| [`terzaghi_stress`](@ref) | ``\boldsymbol{\Sigma} + p\,\boldsymbol{1}`` | the **microstructure** — crack opening and closure |
| [`biot_effective_stress`](@ref) | ``\boldsymbol{\Sigma} + p\,\boldsymbol{B}`` | the **macroscopic** law, which it reduces to the drained one |

They coincide only when ``\boldsymbol{B} = \boldsymbol{1}``. That the *Terzaghi*
measure is the one governing the pore space is the argument of
[barthelemyARMA2011](@cite) § 1.1: the loading ``(\boldsymbol{\Sigma}, p)`` splits
into a dry problem under ``\boldsymbol{\Sigma} + p\,\boldsymbol{1}``, plus a
uniform field that carries no strain singularity and so cannot open or close a
flat crack.

## Drained ↔ undrained

```math
\mathbb{C}^{\mathrm{u}} = \mathbb{C}^{\mathrm{hom}} + M\,\boldsymbol{B} \otimes \boldsymbol{B}
```

via [`undrained_stiffness`](@ref) and [`drained_stiffness`](@ref), with
[`skempton_tensor`](@ref) giving the pore pressure built up by an undrained
stress increment, ``p = -\boldsymbol{B}^{\mathrm{sk}} : \boldsymbol{\Sigma}``.

!!! note "Homogeneous solid phase only"
    These relations need a solid phase with *uniform* elastic properties — a
    rock matrix with pores or fractures. A medium built from two distinct solid
    constituents needs the general Levin/eigenstrain approach, and ``\mathbb{C}_{\mathrm{s}}``
    is then not defined.

## Fluid in the pores

The relations above take the fluid as incompressible. Its bulk modulus enters
the Biot modulus through the keyword `k_f`, and the undrained stiffness is then
the anisotropic Gassmann (Brown–Korringa) relation; the derivations are in
[Levin's theorem](@ref th-levin), §5.

```@example poro
k_f = 2.2                                    # water, same units as k_s
C_d = homogenize(rve, MoriTanaka())
p_f = poroelastic_parameters(C_d, C_s, φ; k_f)
C_u = undrained_stiffness(C_d, p_f.B, p_f.modulus)
(k_d = bulk_shear(best_fit_iso(C_d))[1], k_u = bulk_shear(best_fit_iso(C_u))[1])
```

A fluid **sealed** in its pores is a phase of stiffness ``3k_f\,\mathbb J``
homogenized like any other, and [`pore_pressure_tensor`](@ref) reads its pressure
``p = -\boldsymbol B^{\mathrm{sk}}:\boldsymbol\Sigma`` on the concentration
tensors. For an isolated spherical pore, the stress-driven dilute scheme, all
moduli symbolic, gives one third of Skempton's coefficient,
``k_f(3k_s + 4\mu_s)/(3k_s(3k_f + 4\mu_s))``:

```@example poro
using Symbolics
@variables ks μs kf
sealed = RVE()
add_phase!(sealed, :M, Ellipsoid(1.0), Dict(:C => TensISO{3}(3ks, 2μs)); fraction = :rest)
add_phase!(sealed, :F, Ellipsoid(1.0), Dict(:C => TensISO{3}(3kf, 0)); fraction = 1 // 1000)
Bsk = pore_pressure_tensor(concentration_tensors(sealed, DiluteDual()), :F)
Symbolics.simplify(Symbolics.simplify_fractions(Bsk[1, 1]))
```

Pores that **exchange** fluid with a relaxation time ``\tau`` give a complex
stiffness at the dimensionless frequency ``\omega\tau``, from Gassmann's at
``\omega\tau = 0`` to the sealed pores at ``\omega\tau = \infty``
([`squirt_flow`](@ref)). Two flat crack families and spherical pores:

```@example poro
cracked = RVE()
add_phase!(cracked, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest)
add_phase!(cracked, :c1, Spheroid(1.0e-3), Dict(:C => C_s); fraction = 6.0e-4)
add_phase!(cracked, :c2, Spheroid(1.0e-3; euler_angles = (π / 2, 0.0, 0.0)), Dict(:C => C_s); fraction = 6.0e-4)
add_phase!(cracked, :p, Ellipsoid(1.0), Dict(:C => C_s); fraction = 0.05)
C₃₃(ωτ) = mandel(squirt_flow(cracked, MoriTanaka(), ωτ; fluid = [:c1, :c2, :p], k_f).stiffness)[3, 3]
[(ωτ = x, C₃₃ = C₃₃(x)) for x in (0.0, 0.1, 1.0, 10.0, Inf)]
```

The stiffness of the solid phases is ignored for the fluid families: their
geometry and amounts are what `squirt_flow` reads.

## Where to go next

[Seismic signatures](@ref man-seismic), earlier in the manual, gives what a wave sees
of a cell, its fluid included. [Sensitivities](@ref man-sensitivities)
differentiates the effective properties of the preceding pages with respect to
any input of their RVE. The
Biot coefficients of this page are the material side of
[The coupled poroelastic problem](@ref fe-poro-coupling), where a
finite-element code consumes them, and
[Multiscale elasticity of a hydrating cement paste](@ref app-cement-paste) uses
them to pass from drained to undrained moduli.

Next in this chapter: [Parallelism](@ref man-parallelism) — where the package computes in parallel.
