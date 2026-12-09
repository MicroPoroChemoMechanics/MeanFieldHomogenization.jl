# =============================================================================
#  scheme_integration.jl — plug a `LayeredSpheroid` into the mean-field
#  schemes, in conduction and in elasticity. The elastic entries live at the
#  bottom of this file and go through `elastic_cases.jl`, which needs all three
#  elementary problems: case I alone would give only the axisymmetric block of
#  the concentration tensor.
#
#  Exactly as for `LayeredSphere` (see `LayeredSpheres/scheme_integration.jl`),
#  a composite spheroid has NO Hill tensor: what the schemes need is its
#  whole-inclusion volume-averaged concentration tensors
#
#      ⟨∇T⟩_Ω = A_Ω · ∇T∞ ,       ⟨K∇T⟩_Ω = B_Ω · ∇T∞ ,
#
#  obtained here from the confocal transfer-matrix recurrence of
#  `conductivity.jl` (`spheroid_ba_ratios`)
#  rather than a layer-by-layer sum — the imperfect interfaces couple
#  harmonic degrees, so there is no simple per-layer partition of the
#  average as there is for the sphere. `A_Ω`, `B_Ω` are transversely
#  isotropic about the spheroid's own axis (`TensND.TensTI{2,3}`),
#  `axis`-aligned unless the geometry was built with a tilted `axis`.
#
#  The declared phase property (`K₁` in the scheme dispatch) is
#  accepted for signature compatibility but IGNORED: the layer moduli
#  live in `sphere.moduli`, exactly as for `LayeredSphere`.
#
#  Resistivity-based (compliance-formulation) scheme kernels are, as
#  for `LayeredSphere`, not supported (no `inverse_property_contribution`
#  override) — only Voigt/Reuss (via `layer_property_average` /
#  `layer_inverse_property_average`, volume averages of the LOCAL isotropic
#  layer conductivities, direction-independent) and the dilute/MT/SC/
#  Maxwell/differential kernels that route through
#  `gradient_gradient_concentration` / `flux_gradient_concentration` / `property_contribution`.
# =============================================================================

"""
    is_homogeneous_inclusion(::LayeredSpheroid) -> false

A composite spheroid has no single representative conductivity: its
average flux must be obtained from the transfer-matrix recurrence, not
from ``(\\boldsymbol{K}_1 - \\boldsymbol{K}_0)\\cdot\\boldsymbol{A}``. See [`flux_gradient_concentration`](@ref).
"""
Core.is_homogeneous_inclusion(::LayeredSpheroid) = false

"""
    _spheroid_concentration(s, k₀) -> (αt, αa, βt, βa)

The four real scalars parametrizing the transversely isotropic
gradient (``\\alpha``) and flux (``\\beta``) whole-inclusion concentration tensors,
``t``/``a`` for transverse/axial, computed once from the shared
``(b/a)`` ratios ([`spheroid_ba_ratios`](@ref)).
"""
function _spheroid_concentration(s::LayeredSpheroid{T, N}, k₀) where {T, N}
    MFH_Core._bump!(MFH_Core.LAYER_RECURRENCES)
    qN = s.q[N]
    ba_a, ba_t = spheroid_ba_ratios(s, k₀)
    αa = real(1 + ba_a * _shape_Ta(qN))
    αt = real(1 + ba_t * _shape_Tt(qN))
    βa = real(1 + ba_a * _shape_Ua(qN))
    βt = real(1 + ba_t * _shape_Ut(qN))
    return αt, αa, βt, βa
end

"""
    gradient_gradient_concentration(s::LayeredSpheroid, K₁, K₀; kw...) -> TensTI{2,3}

Whole-inclusion **gradient concentration tensor**
``\\boldsymbol{A}_\\Omega = \\alpha_t\\,(\\boldsymbol{1} - \\underline{n}\\otimes\\underline{n}) + \\alpha_a\\,\\underline{n}\\otimes\\underline{n}`` (``\\underline{n}`` the spheroid's axis), such that
``\\langle\\underline{\\operatorname{grad}}\\,T\\rangle_\\Omega = \\boldsymbol{A}_\\Omega\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty}``. `K₁` is ignored (see the module docstring).
"""
function gradient_gradient_concentration(
        s::LayeredSpheroid{T, N},
        ::TensND.AbstractTens{2, 3},
        K₀::TensND.TensISO{2, 3};
        kw...,
    ) where {T, N}
    k₀ = first(TensND.coefficients(K₀))
    αt, αa, _, _ = _spheroid_concentration(s, k₀)
    return TensND.TensTI{2}(αt, αa, s.axis)
end

"""
    flux_gradient_concentration(s::LayeredSpheroid, K₁, K₀; kw...) -> TensTI{2,3}

Whole-inclusion **average flux** per unit remote gradient,
``\\boldsymbol{B}_\\Omega = k_0\\,\\bigl(\\beta_t\\,(\\boldsymbol{1} - \\underline{n}\\otimes\\underline{n}) + \\beta_a\\,\\underline{n}\\otimes\\underline{n}\\bigr)``,
``\\langle\\boldsymbol{K}\\cdot\\underline{\\operatorname{grad}}\\,T\\rangle_\\Omega = \\boldsymbol{B}_\\Omega\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty}``, `K₁` ignored.

Consistency: `property_contribution = flux_gradient_concentration - K₀ ⋅
gradient_gradient_concentration`, verified in the test suite
(``\\boldsymbol{N}_K = \\boldsymbol{B}_\\Omega - \\boldsymbol{K}_0\\cdot\\boldsymbol{A}_\\Omega``,
the same invariant as `LayeredSphere`'s).
"""
function flux_gradient_concentration(
        s::LayeredSpheroid{T, N},
        ::TensND.AbstractTens{2, 3},
        K₀::TensND.TensISO{2, 3};
        kw...,
    ) where {T, N}
    k₀ = first(TensND.coefficients(K₀))
    _, _, βt, βa = _spheroid_concentration(s, k₀)
    return k₀ * TensND.TensTI{2}(βt, βa, s.axis)
end

"""
    property_contribution(s::LayeredSpheroid, K₁, K₀; kw...) -> TensTI{2,3}

Size-independent **conductivity contribution tensor**
``\\boldsymbol{N}_K = \\boldsymbol{B}_\\Omega - \\boldsymbol{K}_0\\cdot\\boldsymbol{A}_\\Omega``, i.e.
``\\langle\\boldsymbol{K}\\cdot\\underline{\\operatorname{grad}}\\,T\\rangle_\\Omega - \\boldsymbol{K}_0\\cdot\\langle\\underline{\\operatorname{grad}}\\,T\\rangle_\\Omega`` per unit remote
gradient, assembled from the whole-inclusion
average (the spheroid is heterogeneous, so ``(\\boldsymbol{K}_1 - \\boldsymbol{K}_0)\\cdot\\boldsymbol{A}`` does not
apply). `K₁` is ignored (see [`gradient_gradient_concentration`](@ref)).
"""
function Core.property_contribution(
        s::LayeredSpheroid{T, N},
        K₁::TensND.AbstractTens{2, 3},
        K₀::TensND.TensISO{2, 3};
        kw...,
    ) where {T, N}
    return last(Core.concentration_and_contribution(s, K₁, K₀; kw...))
end

"""
    layer_property_average(spheroid, Val(2)) -> TensISO{2,3}

Voigt (volume) average of the layer conductivities, ``\\sum_k f_k\\,k_k``
(scalar, direction-independent — the Voigt/Reuss bounds only ever need
the phase's volume-averaged property, not its shape). A layered spheroid
carries conductivities only.
"""
function layer_property_average(s::LayeredSpheroid{T, N}, ::Val{2}) where {T, N}
    k_layers = _spheroid_layer_moduli(s)
    f = ntuple(k -> layer_volume_fraction(s, k), Val(N))
    return TensND.TensISO{3}(sum(f[k] * k_layers[k] for k in 1:N))
end

layer_property_average(s::LayeredSpheroid, ::TensND.AbstractTens{2, 3}) =
    layer_property_average(s, Val(2))

"""
    layer_inverse_property_average(spheroid, Val(2)) -> TensISO{2,3}

Reuss (volume) average of the layer resistivities, ``\\sum_k f_k/k_k``.
"""
function layer_inverse_property_average(s::LayeredSpheroid{T, N}, ::Val{2}) where {T, N}
    k_layers = _spheroid_layer_moduli(s)
    f = ntuple(k -> layer_volume_fraction(s, k), Val(N))
    return TensND.TensISO{3}(sum(f[k] / k_layers[k] for k in 1:N))
end

layer_inverse_property_average(s::LayeredSpheroid, ::TensND.AbstractTens{2, 3}) =
    layer_inverse_property_average(s, Val(2))

# =============================================================================
#  Bundled concentration + contribution for a confocal layered spheroid
#
#  `property_contribution` already calls BOTH `flux_gradient_concentration` and
#  `gradient_gradient_concentration`, each of which reruns `_spheroid_concentration`
#  (i.e. the confocal transfer-matrix recurrence `spheroid_ba_ratios`).  Add
#  the scheme layer's own `gradient_gradient_concentration` and a Mori-Tanaka phase costs
#  THREE recurrences where `_spheroid_concentration` already returns all four
#  scalars at once.
#
#  Bitwise identical: `A` and `B` are the verbatim expressions of the two
#  concentration functions, and `property_contribution` is the second member
#  of the pair.
# =============================================================================

function Core.concentration_and_contribution(
        s::LayeredSpheroid{T, N},
        ::TensND.AbstractTens{2, 3},
        K₀::TensND.TensISO{2, 3};
        kw...,
    ) where {T, N}
    k₀ = first(TensND.coefficients(K₀))
    αt, αa, βt, βa = _spheroid_concentration(s, k₀)
    A = TensND.TensTI{2}(αt, αa, s.axis)
    B = k₀ * TensND.TensTI{2}(βt, βa, s.axis)
    return (A, B - K₀ ⋅ A)
end

function Core.concentration_and_flux_average(
        s::LayeredSpheroid{T, N},
        ::TensND.AbstractTens{2, 3},
        K₀::TensND.TensISO{2, 3};
        kw...,
    ) where {T, N}
    k₀ = first(TensND.coefficients(K₀))
    αt, αa, βt, βa = _spheroid_concentration(s, k₀)
    return (
        TensND.TensTI{2}(αt, αa, s.axis),
        k₀ * TensND.TensTI{2}(βt, βa, s.axis),
    )
end

# ── Elasticity ──────────────────────────────────────────────────────────────
#
#  Same contract as the conduction entries above and as `LayeredSphere`'s: a
#  composite spheroid has no Hill tensor, so what the schemes consume is its
#  volume-averaged concentration tensor, and `C₁` is IGNORED — the moduli of a
#  composite live in its layers (`layer_modulus`), not in a single phase tensor.
#
#  Case I alone would give only the axisymmetric block; all three elementary
#  problems together give the six coefficients, which is why these arrive with
#  `elastic_cases.jl` and not before.

"""
    gradient_gradient_concentration(s::LayeredSpheroid, C₁, C₀; D, kw...) -> Tens{4,3}

Volume-averaged strain concentration tensor ``\\mathbb{A}`` of an elastic `n`-layer
confocal spheroid, ``\\langle\\boldsymbol{\\varepsilon}\\rangle = \\mathbb{A}:\\boldsymbol{E}``, ready for a mean-field scheme.

`C₁` is accepted for signature compatibility and **ignored**. `D` is the number
of degrees kept per harmonic family, 6 by default and 16 when an interface is a
spring; a single homogeneous spheroid with a perfect interface is exact at any
`D` and reproduces Eshelby, a layered one or a spring converges geometrically.

Prolate and oblate alike, an oblate spheroid going through the complex
substitution ``q = \\mathrm{i}\\tau``. Only the default axis ``\\underline{e}_3`` and perfect or spring
interfaces are supported — see [`spheroid_strain_concentration`](@ref); the
average strain counts the openings of the springs.
"""
function gradient_gradient_concentration(
        s::LayeredSpheroid{T, N},
        ::TensND.AbstractTens{4, 3},
        C₀::TensND.TensISO{4, 3};
        D::Int = _default_degrees(s), kw...,
    ) where {T, N}
    MFH_Core._bump!(MFH_Core.LAYER_RECURRENCES)
    return spheroid_strain_concentration(s, C₀; D, kw...).A
end

"""
    flux_gradient_concentration(s::LayeredSpheroid, C₁, C₀; D, kw...) -> Tens{4,3}

Average stress over an elastic composite spheroid per unit remote strain,

```math
\\langle\\boldsymbol{\\sigma}\\rangle = \\mathbb{A}_{\\sigma\\varepsilon}:\\boldsymbol{E},
\\qquad
\\mathbb{A}_{\\sigma\\varepsilon} = \\sum_k f_k\\,\\mathbb{C}_k : \\mathbb{A}_k ,
```

the stress of layer ``k`` averaging to ``\\mathbb{C}_k:\\mathbb{A}_k:\\boldsymbol{E}``. A spring interface
transmits the traction, so its opening adds to the average strain but not to
the average stress. It is *not* ``\\mathbb{C}_1:\\mathbb{A}``, which the generic method would
return for a homogeneous inclusion. [`flux_flux_concentration`](@ref) follows
from it, and [`property_contribution`](@ref) is
``\\mathbb{A}_{\\sigma\\varepsilon} - \\mathbb{C}_0:\\mathbb{A}``. `C₁` is ignored; `D` as in
[`gradient_gradient_concentration`](@ref).
"""
function flux_gradient_concentration(
        s::LayeredSpheroid{T, N},
        ::TensND.AbstractTens{4, 3},
        C₀::TensND.TensISO{4, 3};
        D::Int = _default_degrees(s), kw...,
    ) where {T, N}
    MFH_Core._bump!(MFH_Core.LAYER_RECURRENCES)
    return _layer_stress_sum(s, spheroid_layer_strain_concentration(s, C₀; D, kw...))
end

# ∑ₖ fₖ ℂₖ : 𝔸ₖ, the average stress of the particle per unit remote strain, from
# the layer strains of `spheroid_layer_strain_concentration`.
_layer_stress_sum(s::LayeredSpheroid{T, N}, r) where {T, N} =
    sum(layer_volume_fraction(s, k) * (layer_modulus(s, k) ⊡ r.layers[k]) for k in 1:N) + r.surface

"""
    property_contribution(s::LayeredSpheroid, C₁, C₀; D, kw...) -> Tens{4,3}

Size-independent **stiffness contribution tensor** of a composite spheroid,

```math
\\mathbb{N} = \\sum_k f_k\\,\\mathbb{C}_k : \\mathbb{A}_k - \\mathbb{C}_0 : \\mathbb{A} ,
```

the average stress over the particle being that of its layers, and its average
strain ``\\mathbb{A}:\\boldsymbol{E}`` counting the openings of its spring
interfaces. With perfect interfaces ``\\mathbb{A} = \\sum_k f_k\\,\\mathbb{A}_k`` and
``\\mathbb{N} = \\sum_k f_k\\,(\\mathbb{C}_k - \\mathbb{C}_0):\\mathbb{A}_k``. Assembled layer by
layer, because a composite spheroid is heterogeneous and the
``(\\mathbb{C}_1 - \\mathbb{C}_0):\\mathbb{A}`` of a homogeneous inhomogeneity does not apply; the
``\\mathbb{A}_k`` and ``\\mathbb{A}`` come from
[`spheroid_layer_strain_concentration`](@ref). `C₁` is ignored.
"""
function MFH_Core.property_contribution(
        s::LayeredSpheroid{T, N},
        C₁::TensND.AbstractTens{4, 3},
        C₀::TensND.TensISO{4, 3};
        D::Int = _default_degrees(s), kw...,
    ) where {T, N}
    return last(MFH_Core.concentration_and_contribution(s, C₁, C₀; D, kw...))
end

# The six elementary problems give the strain of every layer and of the whole
# particle at once: one set of solves for the pair a scheme asks for. `A` is
# the tensor `spheroid_strain_concentration` returns, bit for bit.
function MFH_Core.concentration_and_contribution(
        s::LayeredSpheroid{T, N},
        ::TensND.AbstractTens{4, 3},
        C₀::TensND.TensISO{4, 3};
        D::Int = _default_degrees(s), kw...,
    ) where {T, N}
    MFH_Core._bump!(MFH_Core.LAYER_RECURRENCES)
    r = spheroid_layer_strain_concentration(s, C₀; D, kw...)
    return (r.A, _layer_stress_sum(s, r) - C₀ ⊡ r.A)
end
