# =============================================================================
#  concentration.jl — generic concentration tensors of the dilute Eshelby
#  problem (Kachanov-Sevostianov / Barthélémy et al. 2021).
#
#  Four tensors relate the fields within an inclusion of stiffness `C₁`
#  (or conductivity `K₁`) embedded in an infinite matrix `C₀` (`K₀`) to
#  the remote far-field `ε∞` / `σ∞`:
#
#      gradient_gradient_concentration : ε_inc = A_εε : ε∞
#      flux_gradient_concentration : σ_inc = A_σε : ε∞
#      gradient_flux_concentration : ε_inc = A_εσ : σ∞
#      flux_flux_concentration : σ_inc = A_σσ : σ∞
#
#  The pivot formula (dilute) is
#
#      A_εε = [𝕀 + ℙ(incl, C₀) : (C₁ - C₀)]⁻¹,
#
#  where ℙ = `hill_tensor(incl, C₀)`.  The three remaining tensors are
#  derived algebraically:
#
#      A_σε = C₁ : A_εε
#      A_εσ = A_εε : S₀    (S₀ = C₀⁻¹)
#      A_σσ = C₁ : A_εε : S₀ = A_σε : S₀
#
#  Conductivity analogs (2-tensor fields, 2-tensor Hill/moduli) use
#  the same formulas with `·` in place of `:`.
#
#  Type-genericity: the implementation works for Float64, BigFloat,
#  ForwardDiff.Dual, SymPyPythonCall.Sym and Symbolics.Num so long as `hill_tensor`
#  does; it relies only on TensND algebra (`+`, `-`, `⊡`, `inv`).
# =============================================================================

# The identities are TensND's `tens_Id4(Val(dim), Val(T))` and `tens_Id2(Val(dim), Val(T))`,
# in the dimension and the element type of the problem: the formulas hold in the
# plane (dimension 2) as in space, with the Hill tensor of that dimension.

# =============================================================================
#  Elastic concentration (4-tensor fields)
# =============================================================================

"""
    gradient_gradient_concentration(incl, C₁, C₀; kw...) -> Tens{4,3}

Dilute **strain-strain concentration tensor** ``\\mathbb{A}_{\\varepsilon\\varepsilon}``: connects the
average strain in an `AbstractInclusion` of stiffness `C₁` to the remote
strain ``\\boldsymbol{\\varepsilon}^{\\infty}``:

```math
\\boldsymbol{\\varepsilon}_{\\mathrm{inc}} = \\mathbb{A}_{\\varepsilon\\varepsilon}:\\boldsymbol{\\varepsilon}^{\\infty},
\\qquad
\\mathbb{A}_{\\varepsilon\\varepsilon} = [\\mathbb{I} + \\mathbb{P}(\\mathrm{incl}, \\mathbb{C}_0):(\\mathbb{C}_1 - \\mathbb{C}_0)]^{-1}.
```

Keyword arguments are forwarded to [`hill_tensor`](@ref MeanFieldHomogenization.Elasticity.hill_tensor).

See also [`flux_gradient_concentration`](@ref), [`gradient_flux_concentration`](@ref),
[`flux_flux_concentration`](@ref).
"""
function gradient_gradient_concentration(
        incl::AbstractInclusion,
        C₁::TensND.AbstractTens{4},
        C₀::TensND.AbstractTens{4};
        kw...
    )
    T = promote_type(eltype(C₁), eltype(C₀))
    Core._same_space(incl, C₀)
    P = hill_tensor(incl, C₀; kw...)
    δC = C₁ - C₀
    return inv(TensND.tens_Id4(Val(TensND.dimension(C₀)), Val(T)) + (P ⊡ δC))
end

# The flux of a homogeneous phase, C₁ : A (K₁ ⋅ A in conduction), and through it
# the contribution (C₁ − C₀) : A: one compiled body each, which the single
# functions and the bundles below all call. Written at each site, the same
# expression could be fused differently by the compiler where it is inlined
# (Tensors.jl contracts with `muladd`), and the bundles would then lose the
# bitwise identity they promise.
@noinline _flux_of(C₁::TensND.AbstractTens{4}, A) = C₁ ⊡ A
@noinline _flux_of(K₁::TensND.AbstractTens{2}, A) = K₁ ⋅ A
_contribution_of(P₁, P₀, A) = _flux_of(P₁ - P₀, A)

"""
    flux_gradient_concentration(incl, C₁, C₀; kw...) -> Tens{4,3}

Dilute **stress-strain concentration tensor** ``\\mathbb{A}_{\\sigma\\varepsilon}``:
``\\boldsymbol{\\sigma}_{\\mathrm{inc}} = \\mathbb{A}_{\\sigma\\varepsilon}:\\boldsymbol{\\varepsilon}^{\\infty}``.

!!! warning "The generic method assumes a homogeneous inclusion"
    It evaluates ``\\mathbb{A}_{\\sigma\\varepsilon} = \\mathbb{C}_1:\\mathbb{A}_{\\varepsilon\\varepsilon}``, which holds only when the inclusion
    carries a **single uniform stiffness**. An internally heterogeneous
    inclusion — one whose [`is_homogeneous_inclusion`](@ref MeanFieldHomogenization.Core.is_homogeneous_inclusion) is `false` — has
    no such `C₁`: its average stress has to be assembled from the local
    fields, and the type **must** provide its own method (as `LayeredSphere`
    does). [`flux_flux_concentration`](@ref) is expressed in terms of this function,
    so overriding it here fixes both.
"""
function flux_gradient_concentration(
        incl::AbstractInclusion,
        C₁::TensND.AbstractTens{4},
        C₀::TensND.AbstractTens{4};
        kw...
    )
    _no_generic_stress_side(incl, "flux_gradient_concentration", "C₁ : A_εε")
    return _flux_of(C₁, gradient_gradient_concentration(incl, C₁, C₀; kw...))
end

"""
    _no_generic_stress_side(incl, generic, formula)

Refuse the generic stress-side formula for an inclusion that declares itself
internally heterogeneous.

The warning above this has been in the docstring since the interface was written;
this enforces it. Without the check the generic returns a number — and for a
heterogeneous inclusion that number is wrong, by order one rather than by a
little: measured on a two-layer confocal spheroid, ``\\mathbb{C}_0:\\mathbb{A}_{\\varepsilon\\varepsilon}`` differs from the
inclusion's actual average stress by 110 %.

That is exactly the failure this package guards everywhere else, and it went
unnoticed because a wrong stress side changes no *strain*-side result, so every
test of the strain side keeps passing. It surfaced when a finite-element cell
that measures both sides was compared against the analytic solution of the same
body, and only the stress side disagreed — uniformly, at every aspect ratio,
which is the signature of a wrong quantity rather than a coarse mesh.
"""
function _no_generic_stress_side(incl, generic::AbstractString, formula::AbstractString)
    Core.is_homogeneous_inclusion(incl) && return nothing
    return throw(
        ArgumentError(
            "`$generic` has no generic form for `$(nameof(typeof(incl)))`: it " *
                "declares `is_homogeneous_inclusion == false`, so there is no " *
                "single stiffness for which `$formula` holds, and its average " *
                "stress has to be assembled from the local fields. The type must " *
                "supply its own method — `LayeredSphere`, `LayeredSpheroid`, `FEExcenteredSphere` " *
                "and `FEAxiLayeredSpheroid` do. Returning the generic value here " *
                "would be wrong by order one, not by a discretization error."
        )
    )
end

"""
    gradient_flux_concentration(incl, C₁, C₀; kw...) -> Tens{4,3}

Dilute **strain-stress concentration tensor**
``\\mathbb{A}_{\\varepsilon\\sigma} = \\mathbb{A}_{\\varepsilon\\varepsilon}:\\mathbb{S}_0``:
``\\boldsymbol{\\varepsilon}_{\\mathrm{inc}} = \\mathbb{A}_{\\varepsilon\\sigma}:\\boldsymbol{\\sigma}^{\\infty}``.
``\\mathbb{S}_0 = \\mathbb{C}_0^{-1}`` is built internally.
"""
function gradient_flux_concentration(
        incl::AbstractInclusion,
        C₁::TensND.AbstractTens{4},
        C₀::TensND.AbstractTens{4};
        kw...
    )
    return gradient_gradient_concentration(incl, C₁, C₀; kw...) ⊡ inv(C₀)
end

"""
    flux_flux_concentration(incl, C₁, C₀; kw...) -> Tens{4,3}

Dilute **stress-stress concentration tensor**
``\\mathbb{A}_{\\sigma\\sigma} = \\mathbb{A}_{\\sigma\\varepsilon}:\\mathbb{S}_0``:
``\\boldsymbol{\\sigma}_{\\mathrm{inc}} = \\mathbb{A}_{\\sigma\\sigma}:\\boldsymbol{\\sigma}^{\\infty}``.

Derived from [`flux_gradient_concentration`](@ref) rather than from ``\\mathbb{A}_{\\varepsilon\\varepsilon}`` directly, so
that a heterogeneous inclusion which supplies its own stress-side
concentration gets a correct ``\\mathbb{A}_{\\sigma\\sigma}`` at no extra cost. For a homogeneous inclusion the
two approaches are the same expression (`⊡` is left-associative), hence bitwise
identical.
"""
function flux_flux_concentration(
        incl::AbstractInclusion,
        C₁::TensND.AbstractTens{4},
        C₀::TensND.AbstractTens{4};
        kw...
    )
    return flux_gradient_concentration(incl, C₁, C₀; kw...) ⊡ inv(C₀)
end

# =============================================================================
#  Conductivity concentration (2-tensor fields)
#
#  SIGN CONVENTION.  Hooke carries no minus sign, Fourier and Fick do.  The
#  package removes that asymmetry by taking as the stress analog MINUS the
#  flux,
#
#       σ ≡ -q = K·∇T ,
#
#  which is not bookkeeping: σ·n is then, in both theories, what the exterior
#  transmits to the interior across a surface of normal n — the traction in
#  mechanics, the entering flux in conduction.  Every transport formula is then
#  the elastic one symbol for symbol (∇T ↔ ε, K ↔ ℂ, ℙ ↔ 𝐏, …).
#
#  Consequence for the conduction methods below: the "flux" they carry is
#  σ = -q, which is what lets one generic function serve both orders; each
#  docstring states the quantity explicitly.  See the notation page, section
#  "Elasticity and transport: one set of formulas".
# =============================================================================

"""
    gradient_gradient_concentration(incl, K₁, K₀; kw...) -> Tens{2,3}

Dilute **gradient-gradient concentration tensor** ``\\boldsymbol{A}_{\\nabla\\nabla}`` for the 2nd
order transport problem:

```math
\\underline{\\operatorname{grad}}\\,T_{\\mathrm{inc}} = \\boldsymbol{A}_{\\nabla\\nabla}\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty},
\\qquad
\\boldsymbol{A}_{\\nabla\\nabla} = [\\boldsymbol{1} + \\boldsymbol{P}(\\mathrm{incl}, \\boldsymbol{K}_0)\\cdot(\\boldsymbol{K}_1 - \\boldsymbol{K}_0)]^{-1}.
```

The conduction method: the elastic formula with ``\\mathbb{C}`` replaced by
``\\boldsymbol{K}``.  Keyword arguments are forwarded to [`hill_tensor`](@ref MeanFieldHomogenization.Elasticity.hill_tensor).
"""
function gradient_gradient_concentration(
        incl::AbstractInclusion,
        K₁::TensND.AbstractTens{2},
        K₀::TensND.AbstractTens{2};
        kw...
    )
    T = promote_type(eltype(K₁), eltype(K₀))
    Core._same_space(incl, K₀)
    P = hill_tensor(incl, K₀; kw...)
    δK = K₁ - K₀
    return inv(TensND.tens_Id2(Val(TensND.dimension(K₀)), Val(T)) + (P ⋅ δK))
end

"""
    flux_gradient_concentration(incl, K₁, K₀; kw...) -> Tens{2,3}

Dilute **flux-gradient concentration tensor** ``\\boldsymbol{A}_{q\\nabla}``:
``\\boldsymbol{\\sigma}_{\\mathrm{inc}} = \\boldsymbol{A}_{q\\nabla}\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty}``,
with ``\\boldsymbol{\\sigma} \\equiv -\\underline{q} = \\boldsymbol{K}\\cdot\\underline{\\operatorname{grad}}\\,T`` the stress analog of the package (see the sign note
above this block, and the notation page). It is ``\\boldsymbol{A}_{q\\nabla} = \\boldsymbol{K}_1\\cdot\\boldsymbol{A}_{\\nabla\\nabla}``, so the
quantity it produces is ``\\boldsymbol{K}_1\\cdot\\underline{\\operatorname{grad}}\\,T_{\\mathrm{inc}}``, i.e. minus the flux — exactly what
makes this conduction method the elastic one symbol for symbol.

!!! warning "The generic method assumes a homogeneous inclusion"
    The expression ``\\boldsymbol{A}_{q\\nabla} = \\boldsymbol{K}_1\\cdot\\boldsymbol{A}_{\\nabla\\nabla}`` is valid only for a single uniform
    conductivity. A heterogeneous inclusion must supply its own method;
    [`flux_flux_concentration`](@ref) then follows.
"""
function flux_gradient_concentration(
        incl::AbstractInclusion,
        K₁::TensND.AbstractTens{2},
        K₀::TensND.AbstractTens{2};
        kw...
    )
    _no_generic_stress_side(incl, "flux_gradient_concentration", "K₁ ⋅ A_∇∇")
    return _flux_of(K₁, gradient_gradient_concentration(incl, K₁, K₀; kw...))
end

"""
    gradient_flux_concentration(incl, K₁, K₀; kw...) -> Tens{2,3}

Dilute **gradient-flux concentration tensor**
``\\boldsymbol{A}_{\\nabla q} = \\boldsymbol{A}_{\\nabla\\nabla}\\cdot\\boldsymbol{K}_0^{-1}``:
``\\underline{\\operatorname{grad}}\\,T_{\\mathrm{inc}} = \\boldsymbol{A}_{\\nabla q}\\cdot\\boldsymbol{\\sigma}^{\\infty}``, with
``\\boldsymbol{\\sigma} \\equiv -\\underline{q} = \\boldsymbol{K}_0\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty}`` the stress
analog of the package: the elastic formula symbol for symbol.
"""
function gradient_flux_concentration(
        incl::AbstractInclusion,
        K₁::TensND.AbstractTens{2},
        K₀::TensND.AbstractTens{2};
        kw...
    )
    return gradient_gradient_concentration(incl, K₁, K₀; kw...) ⋅ inv(K₀)
end

"""
    flux_flux_concentration(incl, K₁, K₀; kw...) -> Tens{2,3}

Dilute **flux-flux concentration tensor**
``\\boldsymbol{A}_{qq} = \\boldsymbol{A}_{q\\nabla}\\cdot\\boldsymbol{K}_0^{-1}``:
``\\boldsymbol{\\sigma}_{\\mathrm{inc}} = \\boldsymbol{A}_{qq}\\cdot\\boldsymbol{\\sigma}^{\\infty}``, with
``\\boldsymbol{\\sigma} \\equiv -\\underline{q}`` throughout — both sides carry the same
convention, so the tensor is the elastic ``\\mathbb{A}_{\\sigma\\sigma}`` symbol for symbol.

Derived from [`flux_gradient_concentration`](@ref), so that a heterogeneous
inclusion which supplies that method gets this one too.
"""
function flux_flux_concentration(
        incl::AbstractInclusion,
        K₁::TensND.AbstractTens{2},
        K₀::TensND.AbstractTens{2};
        kw...
    )
    return flux_gradient_concentration(incl, K₁, K₀; kw...) ⋅ inv(K₀)
end

# =============================================================================
#  Bundled concentration + contribution
#
#  Mori-Tanaka and the self-consistent kernels need, per phase, BOTH the
#  dilute concentration tensor `A` and the contribution tensor `N` (resp. the
#  stress average `B`).  Computed separately, each goes through
#  `gradient_gradient_concentration` — hence through `hill_tensor`, the dominant cost of the
#  whole package — with byte-identical arguments.
#
#  The dispatch axis is the INCLUSION CLASS rather than a runtime
#  `is_homogeneous_inclusion` flag: the fallback on `AbstractInclusion` is
#  literally the pair of separate calls, so a future heterogeneous inclusion
#  that forgets to specialize can only be slow, never wrong.  The fast path
#  is restricted to `AbstractEllipsoidalInclusion`, which is homogeneous by
#  construction.
#
#  Every fast path repeats the SAME expressions in the SAME order as the two
#  functions it replaces (`contribution.jl` `property_contribution`,
#  `flux_gradient_concentration` above), so the results are bitwise identical — the
#  benchmark harness asserts exactly that.
# =============================================================================

# ── Safe fallback: any inclusion, including internally heterogeneous ones ────

concentration_and_contribution(
    incl::AbstractInclusion,
    C₁::TensND.AbstractTens{4},
    C₀::TensND.AbstractTens{4};
    kw...
) = (
    gradient_gradient_concentration(incl, C₁, C₀; kw...),
    property_contribution(incl, C₁, C₀; kw...),
)

concentration_and_contribution(
    incl::AbstractInclusion,
    K₁::TensND.AbstractTens{2},
    K₀::TensND.AbstractTens{2};
    kw...
) = (
    gradient_gradient_concentration(incl, K₁, K₀; kw...),
    property_contribution(incl, K₁, K₀; kw...),
)

concentration_and_flux_average(
    incl::AbstractInclusion,
    C₁::TensND.AbstractTens{4},
    C₀::TensND.AbstractTens{4};
    kw...
) = (
    gradient_gradient_concentration(incl, C₁, C₀; kw...),
    flux_gradient_concentration(incl, C₁, C₀; kw...),
)

concentration_and_flux_average(
    incl::AbstractInclusion,
    K₁::TensND.AbstractTens{2},
    K₀::TensND.AbstractTens{2};
    kw...
) = (
    gradient_gradient_concentration(incl, K₁, K₀; kw...),
    flux_gradient_concentration(incl, K₁, K₀; kw...),
)

# ── Homogeneous ellipsoidal fast path: ONE hill_tensor instead of two ────────

function concentration_and_contribution(
        incl::AbstractEllipsoidalInclusion,
        C₁::TensND.AbstractTens{4},
        C₀::TensND.AbstractTens{4};
        kw...
    )
    A = gradient_gradient_concentration(incl, C₁, C₀; kw...)
    return (A, _contribution_of(C₁, C₀, A))
end

function concentration_and_contribution(
        incl::AbstractEllipsoidalInclusion,
        K₁::TensND.AbstractTens{2},
        K₀::TensND.AbstractTens{2};
        kw...
    )
    A = gradient_gradient_concentration(incl, K₁, K₀; kw...)
    return (A, _contribution_of(K₁, K₀, A))
end

function concentration_and_flux_average(
        incl::AbstractEllipsoidalInclusion,
        C₁::TensND.AbstractTens{4},
        C₀::TensND.AbstractTens{4};
        kw...
    )
    A = gradient_gradient_concentration(incl, C₁, C₀; kw...)
    return (A, _flux_of(C₁, A))
end

function concentration_and_flux_average(
        incl::AbstractEllipsoidalInclusion,
        K₁::TensND.AbstractTens{2},
        K₀::TensND.AbstractTens{2};
        kw...
    )
    A = gradient_gradient_concentration(incl, K₁, K₀; kw...)
    return (A, _flux_of(K₁, A))
end
