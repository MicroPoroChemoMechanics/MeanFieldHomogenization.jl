# [Cracks seen as fractures](@id th-fracture-compliance)

!!! info "Before this page"
    [Crack opening displacement and compliance](@ref th-cod-tensors), which define the
    compliance contribution ``\mathbb H`` of a crack, and the scheme pages of this
    chapter, whose estimates are decomposed here.

The two words name two idealizations of a surface across which the
displacement jumps, at two scales.

- A **crack** is a flat inclusion of the microstructure: a surface of
  discontinuity of the displacement bounded in its plane (a disk, an ellipse, a
  ribbon), much smaller than the representative volume and than the wavelength.
  It enters a cell through its density ``\varepsilon`` and its compliance
  contribution ``\mathbb H``, which depends on its shape and on the matrix around
  it ([Crack opening displacement and compliance](@ref th-cod-tensors)).
- A **fracture** is a planar discontinuity that crosses the whole region of
  interest, as a joint or a bedding plane does in a rock mass. Its detail (the
  cracks, the contacts and the voids of its plane) is not described: the plane
  is a *linear-slip interface*, across which the jump of displacement is
  proportional to the traction it transmits,
  ``[\![\underline u]\!] = \boldsymbol S_{\mathrm f}\cdot(\boldsymbol\sigma\cdot\underline n)``,
  ``\boldsymbol S_{\mathrm f}`` its compliance, a symmetric second-rank tensor (a length per
  unit stress). Seismology describes a set of parallel fractures, one every
  length ``L``, by ``\boldsymbol Z = \boldsymbol S_{\mathrm f}/L`` and its normal and
  tangential parts ``Z_N``, ``Z_T`` (§2).

Both change the compliance of the solid in the same way: a family of parallel
flat cracks adds a term of the form that a set of fractures adds (§2). This page
writes the excess compliance of a crack family under each scheme (§1), reads on
it the compliance of the equivalent fracture set (§2), and adds up sets of
fractures (§3), then follows the anisotropy that a stress induces by closing
cracks (§4); the waves of the resulting medium are those of
[TensND](@extref TensND th-plane-waves).

## 1. The excess compliance of a crack family

A scheme gives one effective stiffness ``\mathbb C^{\mathrm{hom}}``. Writing its
compliance as a solid part plus one term per crack family ``i`` of density
``\varepsilon_i``,

```math
\mathbb S^{\mathrm{hom}} = \mathbb S^{\mathrm{solid}}
  + \sum_i \frac{4\pi}{3}\,\varepsilon_i\,\mathbb S_i ,
```

defines the excess compliance ``\Delta\mathbb S_i = (4\pi/3)\,\varepsilon_i\,\mathbb S_i``
of family ``i``. The decomposition is not unique in general: it is read on the
body of each scheme, at its own estimate.

- **Mori–Tanaka**, a matrix ``\mathbb C_s`` and cracks only:
  ``\mathbb C^{\mathrm{MT}} = \mathbb C_s:(\mathbb I + \mathbb H:\mathbb C_s)^{-1}``
  with ``\mathbb H = \sum_i (4\pi/3)\,\varepsilon_i\,\mathbb H_i``, hence
  ``\mathbb S^{\mathrm{MT}} = \mathbb S_s + \mathbb H``: each family adds its own
  ``\mathbb H_i``, computed in the matrix.
- **Stress-driven dilute scheme**: the compliance contributions add up in the
  matrix, ``\mathbb S^{\mathrm{hom}} = \mathbb S_0 + \sum_j \Delta\mathbb S_j``, and the
  same ``\mathbb H_i`` comes out.
- **Dilute, Maxwell, Ponte Castañeda–Willis**: these schemes read
  ``\mathbb C^{\mathrm{hom}} = \mathbb C_0 + \mathbb N_\Sigma:\mathbb R`` with
  ``\mathbb N_\Sigma = \sum_j \mathbb N_j`` the contributions of the phases per unit
  volume and ``\mathbb R = (\mathbb I - \mathbb P_d:\mathbb N_\Sigma)^{-1}``
  (``\mathbb P_d = \mathbb 0`` for the dilute scheme). Since
  ``\mathbb S^{\mathrm{hom}} - \mathbb S_0 = \mathbb S^{\mathrm{hom}}:(\mathbb C_0 - \mathbb C^{\mathrm{hom}}):\mathbb S_0``,

  ```math
  \mathbb S^{\mathrm{hom}} = \mathbb S_0 - \sum_j \mathbb S^{\mathrm{hom}}:\mathbb N_j:\mathbb R:\mathbb S_0 ,
  ```

  and a crack family, ``\mathbb N_i = -(4\pi/3)\,\varepsilon_i\,\mathbb C_0:\mathbb H_i:\mathbb C_0``, has
  ``\mathbb S_i = \mathbb S^{\mathrm{hom}}:\mathbb C_0:\mathbb H_i:\mathbb C_0:\mathbb R:\mathbb S_0``.
- **Self-consistent scheme**: the decomposition of
  [`crack_family_compliances`](@ref MeanFieldHomogenization.Schemes.crack_family_compliances)
  rests on its fixed point, ``\mathbb S_i = \mathbb H_i(\mathbb C^{\mathrm{hom}}):\mathbb C^{\mathrm{hom}}:\langle\mathbb C:\mathbb A\rangle^{-1}``.
- **Differential scheme**: it has no closed form, but its concentration tensors
  carry the strain of the openings of each family per unit density,
  ``\mathbb G_i``, integrated with the medium along the path
  ([The differential scheme](@ref th-differential-scheme)). The mean strain under a
  stress ``\boldsymbol\Sigma`` splits over the phases,
  ``\mathbb S^{\mathrm{hom}}:\boldsymbol\Sigma=\sum_rf_r\,\mathbb A_r:\mathbb S^{\mathrm{hom}}:\boldsymbol\Sigma+\sum_i\varepsilon_i\,\mathbb G_i:\mathbb S^{\mathrm{hom}}:\boldsymbol\Sigma``,
  hence ``\mathbb S_i=\mathbb G_i:\mathbb S^{\mathrm{hom}}/c_i``, ``c_i=4\pi/3`` the
  factor of the density of a crack bounded in its plane. With
  cracks alone, ``\frac{\mathrm d}{\mathrm d\tau}\bigl(\sum_i\varepsilon_i\,\mathbb G_i:\mathbb S\bigr)``
  is the increment of ``\mathbb S`` along the path, so that the solid part is the
  compliance ``\mathbb S_s`` of the matrix, as for Mori–Tanaka, each family
  bringing what it added along the path.

## 2. The compliance of a fracture set

A set of parallel fractures of normal ``\underline n``, one every length ``L``,
each of compliance ``\boldsymbol S_{\mathrm f}`` (the jump of displacement per unit traction across
it), changes the compliance by [schoenberg1995](@cite)

```math
\Delta\mathbb S = \underline n\stackrel{s}{\otimes}\boldsymbol Z\stackrel{s}{\otimes}\underline n,
\qquad
\boldsymbol Z = \boldsymbol S_{\mathrm f}/L ,
```

the symmetrized product ``\stackrel{s}{\otimes}`` making the tensor symmetric in its first
two and in its last two indices:
``\Delta S_{ijkl} = \tfrac14(n_i Z_{jk} n_l + n_j Z_{ik} n_l + n_i Z_{jl} n_k + n_j Z_{il} n_k)``.
One set is exactly the periodic laminate of layers of thickness ``L`` with a
spring interface of compliance ``\boldsymbol S_{\mathrm f}`` ([Laminates](@ref th-laminate)).

Conversely, ``\boldsymbol Z`` is read on ``\Delta\mathbb S``. With
``\boldsymbol M = \underline n\cdot\Delta\mathbb S\cdot\underline n``
(``M_{jk} = n_i\,\Delta S_{ijkl}\,n_l``), the four terms above give

```math
\boldsymbol M = \tfrac14\big(\boldsymbol Z + \underline n\otimes(\boldsymbol Z\cdot\underline n)
  + (\boldsymbol Z\cdot\underline n)\otimes\underline n + Z_N\,\underline n\otimes\underline n\big),
\qquad Z_N = \underline n\cdot\boldsymbol Z\cdot\underline n ,
```

whence ``\underline n\cdot\boldsymbol M\cdot\underline n = Z_N``,
``\boldsymbol Z\cdot\underline n = 2\,\boldsymbol M\cdot\underline n - Z_N\,\underline n`` and

```math
\boldsymbol Z = 4\,\boldsymbol M - \underline n\otimes(\boldsymbol Z\cdot\underline n)
  - (\boldsymbol Z\cdot\underline n)\otimes\underline n - Z_N\,\underline n\otimes\underline n .
```

A set invariant by rotation about its normal has
``\boldsymbol Z = Z_N\,\underline n\otimes\underline n + Z_T\,(\boldsymbol 1 - \underline n\otimes\underline n)``,
with ``Z_T = (\operatorname{tr}\boldsymbol Z - Z_N)/2``. When the excess compliance of a
crack family has the form ``\underline n\stackrel{s}{\otimes}\boldsymbol Z\stackrel{s}{\otimes}\underline n``,
which is the case of flat cracks, whose contribution
``\mathbb H = k\,\underline n\stackrel{s}{\otimes}\boldsymbol B\stackrel{s}{\otimes}\underline n`` has it
([Crack opening displacement and compliance](@ref th-cod-tensors)), these formulas read on
``\Delta\mathbb S_i`` the fracture compliance ``\boldsymbol Z_i`` of the family *as the
scheme sees it*: the stress-driven dilute scheme and Mori–Tanaka give that of
isolated cracks in the matrix, the other schemes one corrected by their own
estimate of the surroundings of the cracks.

## 3. Several sets, and three orthogonal ones

The changes of several sets of fractures add up,
``\mathbb S = \mathbb S_b + \sum_s \underline n_s\stackrel{s}{\otimes}\boldsymbol Z_s\stackrel{s}{\otimes}\underline n_s``,
the sets not interacting. For three orthogonal sets of normals the vectors
``\underline e_i`` of a frame, each invariant about its normal, a set ``i`` changes
in that frame ``\Delta S_{iiii}`` by ``Z_N^i`` and, for ``j \neq i``, ``\Delta S_{ijij}`` by
``Z_T^i/4`` (the formula of §2 with ``\underline n = \underline e_i``), and no other
component. Hence

```math
Z_N^i = \Delta S_{iiii},
\qquad
4\,\Delta S_{ijij} = Z_T^i + Z_T^j ,
\qquad
Z_T^i = 2\,(\Delta S_{ijij} + \Delta S_{ikik} - \Delta S_{jkjk}) ,
```

``(i, j, k)`` a permutation of ``(1, 2, 3)``: the inversion of
[rasolofosaonGJI2000](@citet), eq. (3), who write it in the two-index notation
of compliances, ``\Delta S_{44} = 4\,\Delta S_{2323} = Z_T^2 + Z_T^3``. The other
components of ``\Delta\mathbb S`` in the frame (the couplings
``\Delta S_{iijj}``, and anything outside the orthotropic pattern) are left out.
The frame is that of the best orthotropic approximation of the cracked medium
([`project`](@extref TensND TensND.project) with `:ORTHO` in TensND).

## [4. The anisotropy that a stress induces by closing cracks](@id th-fracture-stress-induced)

A compression closes the cracks it loads normally, the thinnest first: the
crack density, hence the compliance, depends on the stress. A uniaxial stress
closes the cracks normal to it more than the others, and the rock becomes
anisotropic. In an intact solid, the same effect comes from the third-order
elasticity, and [johnsonJGR1996](@citet) measure it
by two coefficients ``a_P`` and ``b_S`` ([third-order elasticity in
TensND](@extref TensND th-third-order)). This section computes the same
coefficients for the closure of cracks.

**The model.** The matrix is isotropic, of Young modulus ``E_0`` and Poisson's
ratio ``\nu_0``. Circular cracks of every orientation, with every crack open,
have the density ``\varepsilon_0`` evenly spread over the unit sphere of normals
``\underline n``. Under an effective stress ``\boldsymbol\Sigma'``, the cracks of normal
``\underline n`` keep open the fraction ``f(\sigma_n)`` of their density, where
``\sigma_n = \underline n\cdot\boldsymbol\Sigma'\cdot\underline n`` is the normal traction on their plane
(negative in compression) and ``f`` is the law of closure of the material law
[`ClosingCrackPoroelasticity`](@ref). Without interaction (the
[`DiluteDual`](@ref MeanFieldHomogenization.Schemes.DiluteDual) estimate), the compliance
is that of [the density tensors](@ref th-cod-density-tensors),

```math
\begin{aligned}
\mathbb S &= \mathbb S_0 + h\Bigl[\tfrac12\bigl(\boldsymbol 1\stackrel{s}{\boxtimes}\boldsymbol\alpha
  + \boldsymbol\alpha\stackrel{s}{\boxtimes}\boldsymbol 1\bigr) - \frac{\nu_0}{2}\,\boldsymbol\beta\Bigr],\\
\boldsymbol\alpha &= \varepsilon_0\bigl\langle f(\sigma_n)\,\underline n\otimes\underline n\bigr\rangle ,\\
\boldsymbol\beta &= \varepsilon_0\bigl\langle f(\sigma_n)\,\underline n\otimes\underline n\otimes\underline n\otimes\underline n\bigr\rangle ,
\end{aligned}
```

``\langle\cdot\rangle`` the average over the unit sphere and
``h = 32(1-\nu_0^2)/(3(2-\nu_0)E_0)``.

**The reference state.** Under a pressure, ``\boldsymbol\Sigma' = -p_0\,\boldsymbol 1``,
every family keeps the same open density ``\varepsilon_o = \varepsilon_0 f(-p_0)``.
With ``\langle\underline n\otimes\underline n\rangle = \boldsymbol 1/3`` and
``\langle\underline n\otimes\underline n\otimes\underline n\otimes\underline n\rangle = (\boldsymbol 1\otimes\boldsymbol 1 + 2\,\mathbb I)/15``
(``\mathbb I`` the identity of symmetric second-order tensors), the change of
compliance is isotropic, and the bulk and shear moduli of the cracked rock are

```math
\frac{1}{3K} = \frac{1}{3K_0} + h\,\varepsilon_o\Bigl(\frac13 - \frac{\nu_0}{6}\Bigr),
\qquad
\frac{1}{2\mu} = \frac{1}{2\mu_0} + h\,\varepsilon_o\Bigl(\frac13 - \frac{\nu_0}{15}\Bigr),
```

those of penny cracks without interaction, ``K/K_0 = 1 - \frac{16(1-\nu_0^2)}{9(1-2\nu_0)}\varepsilon_o``
to first order. ``\lambda = K - 2\mu/3`` and ``\mu`` are the Lamé moduli of the
reference.

**A uniaxial stress.** A compression ``\sigma > 0`` added along ``\underline e_3``,
``\boldsymbol\Sigma' = -p_0\,\boldsymbol 1 - \sigma\,\underline e_3\otimes\underline e_3``, changes the
normal traction of the cracks of normal ``\underline n`` by ``-\sigma n_3^2``. At
``\sigma = 0``, all of them have the same ``f'(-p_0)``, and

```math
\frac{\mathrm d\mathbb S}{\mathrm d\sigma} = -\kappa\,\mathbb X ,
\qquad
\kappa = h\,\varepsilon_0\,f'(-p_0),
\qquad
\mathbb X = \tfrac12\bigl(\boldsymbol 1\stackrel{s}{\boxtimes}\boldsymbol A + \boldsymbol A\stackrel{s}{\boxtimes}\boldsymbol 1\bigr)
  - \frac{\nu_0}{2}\,\mathbb B ,
```

with ``\boldsymbol A = \langle n_3^2\,\underline n\otimes\underline n\rangle`` and
``\mathbb B = \langle n_3^2\,\underline n\otimes\underline n\otimes\underline n\otimes\underline n\rangle``,
moments of order four and six of the sphere:
``\boldsymbol A = (\boldsymbol 1 + 2\,\underline e_3\otimes\underline e_3)/15``, and ``105\,B_{ijkl}`` is the sum of the
products of Kronecker deltas over the 15 ways of pairing the six indices
``(i, j, k, l, 3, 3)``. For the exponential closure ``f = \exp(\sigma_n/\sigma_c)`` in
compression, ``\kappa = h\,\varepsilon_o/\sigma_c``. The components that the waves along
``\underline e_3`` and ``\underline e_1`` need follow:

| component | of ``\tfrac12(\boldsymbol 1\stackrel{s}{\boxtimes}\boldsymbol A + \boldsymbol A\stackrel{s}{\boxtimes}\boldsymbol 1)`` | of ``\mathbb B`` | ``\mathbb X`` |
|:--|:--|:--|:--|
| ``X_{3333}`` | ``A_{33} = 1/5`` | ``\langle n_3^6\rangle = 1/7`` | ``1/5 - \nu_0/14`` |
| ``X_{1111}`` | ``A_{11} = 1/15`` | ``\langle n_1^4 n_3^2\rangle = 1/35`` | ``1/15 - \nu_0/70`` |
| ``X_{1313}`` | ``(A_{33} + A_{11})/4 = 1/15`` | ``\langle n_1^2 n_3^4\rangle = 1/35`` | ``1/15 - \nu_0/70`` |
| ``X_{1212}`` | ``A_{11}/2 = 1/30`` | ``\langle n_1^2 n_2^2 n_3^2\rangle = 1/105`` | ``1/30 - \nu_0/210`` |
| ``X_{kk33}`` | ``A_{33} = 1/5`` | ``\langle n_3^4\rangle = 1/5`` | ``1/5 - \nu_0/10`` |
| ``X_{kk11}`` | ``A_{11} = 1/15`` | ``\langle n_1^2 n_3^2\rangle = 1/15`` | ``1/15 - \nu_0/30`` |
| ``X_{kkll}`` | ``\operatorname{tr}\boldsymbol A = 1/3`` | ``\langle n_3^2\rangle = 1/3`` | ``1/3 - \nu_0/6`` |

The stiffness changes by ``\mathrm d\mathbb C/\mathrm d\sigma = -\mathbb C:(\mathrm d\mathbb S/\mathrm d\sigma):\mathbb C = \kappa\,\mathbb Y``,
``\mathbb Y = \mathbb C:\mathbb X:\mathbb C``, and with the isotropic reference
``\mathbb C = \lambda\,\boldsymbol 1\otimes\boldsymbol 1 + 2\mu\,\mathbb I``,

```math
\mathbb Y = \lambda^2\,(\boldsymbol 1:\mathbb X:\boldsymbol 1)\,\boldsymbol 1\otimes\boldsymbol 1
  + 2\lambda\mu\,\bigl(\boldsymbol 1\otimes(\boldsymbol 1:\mathbb X) + (\mathbb X:\boldsymbol 1)\otimes\boldsymbol 1\bigr) + 4\mu^2\,\mathbb X ,
```

```@raw html
<div class="index-form">
```

```math
C_{ijkl} = \lambda\,\delta_{ij}\delta_{kl} + \mu(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}),
\qquad
Y_{ijkl} = \lambda^2\,\delta_{ij}\delta_{kl}\,X_{mmnn}
  + 2\lambda\mu\,\bigl(\delta_{ij}\,X_{mmkl} + X_{ijmm}\,\delta_{kl}\bigr) + 4\mu^2\,X_{ijkl}
```

```@raw html
</div>
```


**The waves.** The modulus ``M = \rho_0V^2`` of a wave of propagation
``\underline n`` and polarization ``\underline q`` is
``\underline q\cdot\boldsymbol\Gamma(\underline n)\cdot\underline q = (\underline q\stackrel{s}{\otimes}\underline n):\mathbb C:(\underline q\stackrel{s}{\otimes}\underline n)``.
The P wave along the stress has ``M = C_{3333}``, the one across it
``C_{1111}``; the S wave across it is ``C_{1313}`` when polarized along the stress
(``S_1``) and ``C_{1212}`` when polarized normal to both (``S_2``). Their
derivatives are ``\kappa\,Y_{3333}``, ``\kappa\,Y_{1111}``, ``\kappa\,Y_{1313}``,
``\kappa\,Y_{1212}``. Since ``V`` varies as ``\sqrt M``,
``\mathrm dV/V = \mathrm dM/(2M)``, and the coefficients defined by
``(V_{P\parallel} - V_{P\perp})/V_{P\parallel} \simeq -\sigma\,a_P`` and
``(V_{S_1} - V_{S_2})/V_{S_1} \simeq -\sigma\,b_S`` are

```math
\begin{aligned}
a_P &= -\kappa\,\frac{Y_{3333} - Y_{1111}}{2(\lambda + 2\mu)}
    = -\frac{2\kappa\mu}{15}\,\frac{\lambda(2 - \nu_0) + \mu\,(2 - 6\nu_0/7)}{\lambda + 2\mu},\\
b_S &= -\kappa\,\frac{Y_{1313} - Y_{1212}}{2\mu}
= -2\kappa\mu\Bigl(\frac{1}{30} - \frac{\nu_0}{105}\Bigr).
\end{aligned}
```

Both are negative, as those of the rocks measured by
[johnsonJGR1996](@citet) (for ``\lambda \ge 0``): a compression stiffens most
the waves that it loads most. Both are proportional to ``\kappa``, which holds
the density, the pressure and the law of closure; their ratio does not depend
on these,

```math
\frac{a_P}{b_S} = \frac{\lambda(2 - \nu_0) + \mu\,(2 - 6\nu_0/7)}{15\,(\lambda + 2\mu)\,(1/30 - \nu_0/105)} ,
```

but only on the moduli of the reference and on the Poisson ratio of the
matrix. One more consequence of a tangent stiffness with the major and minor
symmetries: the shear wave along the stress, polarized across it, and the shear
wave across the stress, polarized along it, have the same modulus
``C_{1313} = C_{3131}``, hence the same derivative. In the third-order elasticity of
a solid, the prestress adds a term to the acoustic tensor, which is no longer
symmetric, and the two derivatives differ.

[An application](@ref app-stress-induced-anisotropy) computes these coefficients
for a rock under confinement, with and without interactions, and compares
their ratio with the rocks of [johnsonJGR1996](@citet).

## 5. Mass density

The waves need the mass density of the cell, the volume average of the
densities of its phases: the Voigt average of the phase property ``\rho``. A crack
family, of no volume, contributes nothing.

## 6. In the package

[`fracture_compliance`](@ref) reads ``\boldsymbol Z``, ``Z_N`` and ``Z_T`` of a crack family
under a scheme, [`slip_compliance`](@ref) the formula of §2 on a given change of
compliance, [`linear_slip_change`](@ref) and [`fractured_stiffness`](@ref) build the
medium of §3, [`orthogonal_fracture_compliances`](@ref) inverts three orthogonal
sets, and [`average_density`](@ref) gives ``\rho``. The coefficients of §4 are
[`acoustoelastic_coefficients`](@ref MeanFieldHomogenization.MaterialLaws.TensND.acoustoelastic_coefficients(::MeanFieldHomogenization.MaterialLaws.ClosingCrackLaw, ::MeanFieldHomogenization.MaterialLaws.TensND.AbstractTens{2, 3}))
of a [`ClosingCrackPoroelasticity`](@ref) law, for any distribution of crack
families and any scheme. Their syntax is in
[Seismic signatures](@ref man-seismic).

## Where to go next

The next page, [Levin's theorem](@ref th-levin), draws from the
concentration tensors of the same schemes the response to free strains and
prestresses, among which the pressure of a fluid in the cracks. The cracks of a
plane interact explicitly, through the tractions each sends onto the others, in
[Interacting cracks](@ref th-interacting-cracks).
