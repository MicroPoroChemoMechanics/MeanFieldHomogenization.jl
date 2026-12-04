# =============================================================================
#  layered_alv.jl — n-layer composite sphere in an ALV matrix.
#
#  Extends the elastic Hervé-Zaoui recurrence
#  ([@LayeredSpheres/bulk_recurrence.jl]) to the aging linear
#  viscoelastic setting by replacing every scalar modulus (κ, μ) with
#  its `(n×n)` trapezoidal Volterra matrix.  Each scalar transfer-
#  matrix entry of the elastic 2×2 transfer becomes a Volterra
#  combination of those `n×n` matrices ; the full bulk transfer is
#  thus a `(2n × 2n)` block matrix.
#
#  Reference : Hervé & Zaoui 1993 (elastic) ; ECHOES manual ch07
#  §"n-layer ALV" ; honorioIJSS2017.
#
#  This file delivers BOTH the **bulk (Y₀ harmonic)** and the
#  **shear (Y₂ harmonic)** ALV recurrences, plus the corresponding
#  per-layer concentration matrices and the ALV interface transfers.
#  Both are exercised (incl. an N=2 cross-check against ECHOES Python)
#  in `test/Viscoelasticity/test_layered_alv.jl`.
# =============================================================================

# Imports for `LayeredSphere`, `layer_modulus`, `layer_interface`,
# `PerfectInterface`, etc. are pulled in by the module root
# (`Viscoelasticity.jl`).

# ── Helpers : extract scalar (κ, μ) Volterra matrices for each layer ────────

"""
    _ALVReference

Reference medium a layered-sphere ALV kernel is evaluated against:
either the matrix `ViscoLaw` — the usual case, where the reference is
fixed and known symbolically — or an already-discretized ``6n\\times 6n``
relaxation matrix.  The latter is what the self-consistent and
differential schemes need: their reference is the *running* effective
medium, which exists only as a block matrix.  Same role as the `_at`
suffix on the crack kernels (`property_contribution_alv_at`).
"""
const _ALVReference = Union{ViscoLaw, AbstractMatrix}

# The Volterra matrices of the moduli of the layers and of the reference on a
# grid (`_bulk_layer_moduli_alv`), discretized once and handed, in the place of
# the reference, to the recurrences that would each discretize them again.
struct _LayerKernels{L, M}
    layers::L
    M_κ_0::M
    M_μ_0::M
end
const _LayerReference = Union{_ALVReference, _LayerKernels}

# The layered inclusions of the ALV pipeline: no Hill kernel, their concentration
# and contribution come from their own recurrences.
const _LayeredALV = Union{LayeredSphere, LayeredCylinder}
# The layered inclusions that enter the dilute, Mori–Tanaka and Maxwell schemes
# through their own concentration and contribution: the spheroid is solved in
# `layered_spheroid_alv.jl` and takes no other path.
const _LayeredSchemeALV = Union{_LayeredALV, LayeredSpheroid}

# The 6n × 6n relaxation matrix of a reference: a law is discretized (one in
# `:creep` mode, a compliance, inverted to its relaxation), a running reference
# already is one.
_reference_relaxation_alv(law::AbstractViscoLaw, times) = _trapezoidal_relaxation(law, times, 6)
_reference_relaxation_alv(R::AbstractMatrix, times) = R

"""
    _bulk_layer_moduli_alv(sphere, C0_ref, times) -> (NTuple{N,(M_κ, M_μ)}, M_κ_0, M_μ_0)

Trapezoidal ``n\\times n`` matrices of ``k(t,t')`` and ``\\mu(t,t')`` for every
layer of `sphere` plus the matrix reference `C0_ref` (whose iso
parameters are extracted from its trapezoidal block matrix, or read
directly off it when the reference is already a block matrix).

The per-layer kernels must be `ViscoLaw`s returning iso 4-tensors
(`TensISO{4,3}`) or stored as elastic `TensISO{4,3}` (auto-wrapped in a
Heaviside law).
"""
function _bulk_layer_moduli_alv(
        sphere::Union{LayeredSphere{T, N}, LayeredSpheroid{T, N}},
        C0_law::_ALVReference,
        times::AbstractVector{<:Real}
    ) where {T, N}
    n = length(times)
    # Matrix kernel : iso scalar matrices.
    α0, β0 = iso_params_from_blocks(_reference_relaxation_alv(C0_law, times))
    M_κ_0 = α0 ./ 3
    M_μ_0 = β0 ./ 2

    # Per-layer kernels.
    layers = ntuple(k -> _layer_iso_volterra(layer_modulus(sphere, k), times), N)
    # An incompressible or rigid layer has no Volterra matrix: its entries are
    # infinite, and the recurrences would fail inside a factorization with a
    # message that names neither the layer nor the cause.
    for k in 1:N, M in layers[k]
        any(_nonfinite, M) && throw(
            ArgumentError(
                "layer $k of the $(nameof(typeof(sphere))) has an infinite modulus (k = ∞ or μ = ∞): " *
                    "the ALV recurrences need the Volterra matrices of the moduli, which it " *
                    "does not have. The elastic $(nameof(typeof(sphere))) functions treat k = ∞ exactly."
            )
        )
    end
    (any(_nonfinite, M_κ_0) || any(_nonfinite, M_μ_0)) &&
        throw(ArgumentError("the reference medium of the $(nameof(typeof(sphere))) has an infinite modulus"))
    return layers, M_κ_0, M_μ_0
end

_bulk_layer_moduli_alv(::LayeredSphere, k::_LayerKernels, ::AbstractVector{<:Real}) = (k.layers, k.M_κ_0, k.M_μ_0)
_layer_kernels(sphere::LayeredSphere, C0_law::_ALVReference, times) = _LayerKernels(_bulk_layer_moduli_alv(sphere, C0_law, times)...)
_layer_kernels(::LayeredSphere, k::_LayerKernels, times) = k

# A kernel entry that is not a finite number. Only a float can be infinite here:
# a dual number or a symbolic entry is let through.
_nonfinite(x) = false
_nonfinite(x::AbstractFloat) = !isfinite(x)

# Convert a per-layer modulus value (either a `TensISO{4,3}` or a
# `ViscoLaw` returning `TensISO{4,3}`) to scalar `(M_κ, M_μ)` n×n
# Volterra matrices.  An elastic `TensISO{4,3}` is implicitly wrapped
# in a Heaviside law, and a law in `:creep` mode is inverted to its relaxation.
function _layer_iso_volterra(C, times::AbstractVector{<:Real})
    R = _trapezoidal_relaxation(_as_visco_law(C), times, 6)
    α, β = iso_params_from_blocks(R)
    return (α ./ 3, β ./ 2)   # (M_κ, M_μ)
end
_layer_iso_volterra(C::TensND.ChartTens, ::AbstractVector{<:Real}) = _no_radial_alv(C)

# A layer transversely isotropic about the radial direction (a field of
# TensND) is solved in elasticity and in conduction only.
_no_radial_alv(P) = throw(
    ArgumentError(
        "aging viscoelasticity is not available for a layer transversely isotropic about the radial " *
            "direction; got $(P)"
    )
)

# ── Interface parameter promotion ──────────────────────────────────────────

"""
    _iface_param_volterra(p, times, n) -> Matrix{T}

The ``n\\times n`` Volterra block of an interface parameter, ``p\\,\\mathbb 1_n``.
The parameters of the interfaces are numbers (`SpringInterface{T <: Number}`,
`MembraneInterface{T <: Number}`), constant in time: an interface does not
age, whatever the layers on either side of it do.
"""
function _iface_param_volterra(p::Real, times::AbstractVector, n::Int)
    T = typeof(p)
    return p * Matrix{T}(I, n, n)
end


# ── Bulk (2n × 2n, mode-major) ALV interface transfer matrices ─────────────
#
# State vector (mode-major) : s = (u_r-block ; σ_rr-block) of size 2n × m.
# Mirror of `LayeredSpheres._bulk_interface_T` with each scalar entry of
# the elastic 2×2 jump matrix promoted to an n × n Volterra block.

"""
    _bulk_interface_T_alv(intf, M_κ, M_μ, r, times, n) -> Matrix{T}

``2n\\times 2n`` jump matrix for the **bulk** (``Y_0``-harmonic) ALV state at
the interface of type `intf` located at radius ``r``.  The adjacent
layer Volterra moduli `(M_κ, M_μ)` are passed in for type promotion.

Only the [`SpringInterface`](@ref) (primal, displacement jump driven by the
compliance ``s_n = 1/k_n``) is needed: the callers ask for the displacement jump
of the interfaces that have one, and a perfect interface or a membrane has none.
The interface parameters are constant in time (see `_iface_param_volterra`).
"""
function _bulk_interface_T_alv(
        intf::SpringInterface, M_κ, M_μ, r,
        times::AbstractVector, n::Int
    )
    M_kn = _iface_param_volterra(intf.sn, times, n)   # stored COMPLIANCE
    T = promote_type(eltype(M_κ), eltype(M_μ), eltype(M_kn))
    Id = Matrix{T}(I, n, n)
    M = zeros(T, 2 * n, 2 * n)
    M[1:n, 1:n] = Id
    M[1:n, (n + 1):(2n)] = T.(M_kn)
    M[(n + 1):(2n), (n + 1):(2n)] = Id
    return M
end

# ── Closed-form bulk (Y₀) transition at an interface ───────────────────────
#
# At an interface located at radius R between adjacent layers (κ_a, μ_a)
# and (κ_b, μ_b), the bulk amplitudes (A, B) — coefficients of the two
# fundamental modes `u_r = A r` and `u_r = B / r²` — transform as
#     [A_b]                            [A_a]
#     [B_b]   =   T_interface(R) ·     [B_a]
#
# where `T_interface(R)` is a 2×2 matrix derived from continuity of
# (u_r, σ_rr) across the interface (perfect) or from the chosen jump
# law (spring / membrane).  Each entry has the form
# `(linear-in-κ, μ) / (3κ_b + 4μ_b)`, so for any non-degenerate
# moduli — *including* near-zero soft phases — the transition stays
# numerically well-conditioned.  This avoids the catastrophic
# cancellation that arises when computing
# `M(r_out; κ, μ) · M(r_in; κ, μ)^{-1}` on a fundamental matrix
# whose `σ`-rows are O(μ) and `(U, V)`-rows are O(1).
#
# The denominator `3κ_b + 4μ_b` is `> 0` for any non-vacuum layer and
# is inverted via [`volterra_divide`](@ref) so that, for soft phases,
# we never form an explicit `(3κ_b + 4μ_b)^{-vol}` whose entries
# would scale as `1 / κ`.

"""
    _bulk_transition_alv(intf, M_κ_a, M_μ_a, M_κ_b, M_μ_b, R, times, n)
        -> NTuple{4, Matrix}

Closed-form ``2\\times 2`` block bulk transition at the interface located
at radius ``R`` between the inner layer `(M_κ_a, M_μ_a)` and the outer
layer `(M_κ_b, M_μ_b)`.  Returns the four ``n\\times n`` Volterra blocks
``(T_{11}, T_{12}, T_{21}, T_{22})`` of the amplitude transition

```math
\\begin{bmatrix} A_b \\\\ B_b \\end{bmatrix}
= \\begin{bmatrix} T_{11} & T_{12} \\\\ T_{21} & T_{22} \\end{bmatrix}
  \\begin{bmatrix} A_a \\\\ B_a \\end{bmatrix}
```

Numerically stable for arbitrary modulus contrasts (soft pores in a
solid matrix, step-activated `ViscoLaw`s, etc.).
"""
function _bulk_transition_alv(
        ::PerfectInterface,
        M_κ_a, M_μ_a, M_κ_b, M_μ_b,
        R::Real, times::AbstractVector, n::Int
    )
    R³ = R^3
    Sb = 3 .* M_κ_b .+ 4 .* M_μ_b   # 3κ_b + 4μ_b (denominator)
    # Hervé–Zaoui closed-form: T = M_b^{-1} · M_a → inverse on the LEFT.
    # T11 = U_b · (3κ_a + 4μ_b)
    T11 = volterra_left_divide(Sb, 3 .* M_κ_a .+ 4 .* M_μ_b; block_size = 1)
    # T12 = (4/R³) U_b · (μ_b - μ_a)
    T12 = volterra_left_divide(Sb, (4 / R³) .* (M_μ_b .- M_μ_a); block_size = 1)
    # T21 = 3R³ U_b · (κ_b - κ_a)
    T21 = volterra_left_divide(Sb, (-3 * R³) .* (M_κ_a .- M_κ_b); block_size = 1)
    # T22 = U_b · (3κ_b + 4μ_a)
    T22 = volterra_left_divide(Sb, 3 .* M_κ_b .+ 4 .* M_μ_a; block_size = 1)
    return (T11, T12, T21, T22)
end

function _bulk_transition_alv(
        intf::SpringInterface,
        M_κ_a, M_μ_a, M_κ_b, M_μ_b,
        R::Real, times::AbstractVector, n::Int
    )
    R² = R^2
    R³ = R^3
    R⁴ = R^4
    Sb = 3 .* M_κ_b .+ 4 .* M_μ_b
    M_kn = _iface_param_volterra(intf.sn, times, n)   # stored COMPLIANCE
    # Numerators (`u_b = u_a + s_n σ_a`, `σ_b = σ_a` → augmented bulk transition;
    # `M_kn` already holds the COMPLIANCE block `s_n = 1/kn`). Each product is
    # written in the order of the composition it comes from, outer modulus, then
    # compliance, then inner modulus: aging moduli do not commute.
    num11 = 3 .* M_κ_a .+ 4 .* M_μ_b .+ (12 / R) .* (M_μ_b * (M_kn * M_κ_a))
    num12 = (4 / R³) .* (M_μ_b .- M_μ_a) .- (16 / R⁴) .* (M_μ_b * (M_kn * M_μ_a))
    num21 = (-3 * R³) .* (M_κ_a .- M_κ_b) .+ (9 * R²) .* (M_κ_b * (M_kn * M_κ_a))
    num22 = 3 .* M_κ_b .+ 4 .* M_μ_a .- (12 / R) .* (M_κ_b * (M_kn * M_μ_a))
    return (
        volterra_left_divide(Sb, num11; block_size = 1),
        volterra_left_divide(Sb, num12; block_size = 1),
        volterra_left_divide(Sb, num21; block_size = 1),
        volterra_left_divide(Sb, num22; block_size = 1),
    )
end

function _bulk_transition_alv(
        intf::MembraneInterface,
        M_κ_a, M_μ_a, M_κ_b, M_μ_b,
        R::Real, times::AbstractVector, n::Int
    )
    R² = R^2
    R³ = R^3
    R⁴ = R^4
    Sb = 3 .* M_κ_b .+ 4 .* M_μ_b
    M_κs = _iface_param_volterra(intf.κs, times, n)
    # Numerators (`u_b = u_a`, `σ_b = σ_a + 4 κ_s/R² u_a`).
    num11 = 3 .* M_κ_a .+ 4 .* M_μ_b .+ (4 / R) .* M_κs
    num12 = (4 / R³) .* (M_μ_b .- M_μ_a) .+ (4 / R⁴) .* M_κs
    num21 = (-3 * R³) .* (M_κ_a .- M_κ_b) .- (4 * R²) .* M_κs
    num22 = 3 .* M_κ_b .+ 4 .* M_μ_a .- (4 / R) .* M_κs
    return (
        volterra_left_divide(Sb, num11; block_size = 1),
        volterra_left_divide(Sb, num12; block_size = 1),
        volterra_left_divide(Sb, num21; block_size = 1),
        volterra_left_divide(Sb, num22; block_size = 1),
    )
end

# ── Bulk recurrence in amplitude space ──────────────────────────────────────

"""
    bulk_amplitude_seq_alv(sphere, C0_law, times)
        -> (NTuple{N, (A_k, B_k)}, A_M, B_M)

Forward-propagate the bulk mode amplitudes ``(A_k, B_k)`` (each an
``n\\times n`` Volterra matrix) layer by layer using closed-form interface
transitions.  Core regularity sets ``B_1 = 0`` and the amplitude seed
is ``A_1 = \\mathbb 1_n``.  Returns the inner-layer amplitudes plus the
matrix-side ``(A_{\\infty}, B_{\\infty})`` (`A_M`, `B_M`).

Supports `PerfectInterface`, `SpringInterface` (primal) and
`MembraneInterface` (dual) — same set as the σ-state recurrence —
but with no matrix inversion of a fundamental ``\\mathbf{M}(r; k, \\mu)``.  The
only inversions performed are `volterra_divide` by ``3k + 4\\mu``, which
remain stable for any non-degenerate modulus.
"""
function bulk_amplitude_seq_alv(
        sphere::LayeredSphere{T, N},
        C0_law::_LayerReference,
        times::AbstractVector{<:Real}
    ) where {T, N}
    layers, M_κ_0, M_μ_0 = _bulk_layer_moduli_alv(sphere, C0_law, times)
    n = length(times)
    radii = sphere.radii

    # Over EVERY layer and interface, not just the first: the amplitudes are
    # propagated outward, so a `Dual` in any layer's modulus or interface
    # parameter (autodiff with respect to one layer of the coating) reaches
    # `A` / `B` before the recurrence ends.
    Telt = promote_type(
        eltype(M_κ_0), eltype(M_μ_0), interfaces_eltype(sphere.interfaces),
        (eltype(m) for lay in layers for m in lay)...
    )
    Id = Matrix{Telt}(I, n, n)
    Z = zeros(Telt, n, n)

    A = Vector{Matrix{Telt}}(undef, N)
    B = Vector{Matrix{Telt}}(undef, N)
    A[1] = copy(Id)
    B[1] = copy(Z)

    # Walk through the N interfaces.  Interface k (radius radii[k]) sits
    # between layer k and layer k+1 (or the matrix when k == N).
    A_curr = A[1]
    B_curr = B[1]
    for k in 1:N
        intf = layer_interface(sphere, k)
        (M_κ_a, M_μ_a) = layers[k]
        if k < N
            (M_κ_b, M_μ_b) = layers[k + 1]
        else
            (M_κ_b, M_μ_b) = (M_κ_0, M_μ_0)
        end
        T11, T12, T21, T22 = _bulk_transition_alv(
            intf,
            M_κ_a, M_μ_a, M_κ_b, M_μ_b, radii[k], times, n
        )
        A_new = T11 * A_curr + T12 * B_curr
        B_new = T21 * A_curr + T22 * B_curr
        A_curr = A_new
        B_curr = B_new
        if k < N
            A[k + 1] = copy(A_curr)
            B[k + 1] = copy(B_curr)
        end
    end
    # `A_curr`, `B_curr` now hold matrix-side amplitudes at r_N⁺.
    return (ntuple(k -> (A[k], B[k]), N), A_curr, B_curr)
end

"""
    bulk_concentration_alv(sphere, C0_law, times) -> NTuple{N, Matrix}

Per-layer bulk concentration matrices ``\\alpha_k(t,t')`` (``n\\times n`` each), such
that ``\\langle\\varepsilon_{\\mathrm{v}}\\rangle_k = \\alpha_k\\circ\\varepsilon_{\\mathrm{v}}^{\\infty}`` in the Volterra sense.

For the bulk ``Y_0`` harmonic, the volume-averaged volumetric strain in
layer ``k`` is exactly ``3A_k`` (the mode-2 amplitude ``B_k`` has
``u_r = B_k/r^2`` ⇒ traceless contribution).  Therefore
``\\alpha_k = A_k\\circ A_{\\infty}^{-1^{\\circ}}`` with ``A_{\\infty}`` the matrix-side mode-1 amplitude.

Implementation : amplitude-space recurrence with closed-form
interface transitions ([`bulk_amplitude_seq_alv`](@ref)).  Stable
for arbitrary modulus contrasts (pores, step-activated layers …).

Reference: [herve1993](@cite) (elastic); ECHOES manual ch07
§"n-layer ALV bulk recurrence"; [honorioIJSS2017](@cite).
"""
function bulk_concentration_alv(
        sphere::LayeredSphere{T, N},
        C0_law::_LayerReference,
        times::AbstractVector{<:Real}
    ) where {T, N}
    inside_amps, A_M, _ = bulk_amplitude_seq_alv(sphere, C0_law, times)
    A_M_inv = volterra_inverse(A_M; block_size = 1)
    return ntuple(N) do k
        A_k, _ = inside_amps[k]
        A_k * A_M_inv
    end
end

"""
    bulk_state_seq_alv(sphere, C0_law, times)
        -> (inside_states::NTuple{N, Matrix}, s_matrix::Matrix)

Wrapper that exposes the σ-state form of the
bulk recurrence: at each layer ``k``, reconstruct the ``2n\\times n`` block
``(u_r; \\sigma_{rr})`` from the per-layer amplitudes via
``u_r = A_k r_k + B_k/r_k^2`` and ``\\sigma_{rr} = 3k_k A_k - 4\\mu_k B_k/r_k^3``.

Most users should rely on [`bulk_concentration_alv`](@ref) directly.
This helper serves the test that asserts the
matrix-side state matches the analytical Hervé-Zaoui boundary
condition.
"""
function bulk_state_seq_alv(
        sphere::LayeredSphere{T, N},
        C0_law::_LayerReference,
        times::AbstractVector{<:Real}
    ) where {T, N}
    layers, M_κ_0, M_μ_0 = _bulk_layer_moduli_alv(sphere, C0_law, times)
    inside_amps, A_M, B_M = bulk_amplitude_seq_alv(sphere, C0_law, times)
    n = length(times)
    radii = sphere.radii
    Telt = eltype(A_M)

    function pack_state(r, M_κ, M_μ, A, B)
        s = zeros(Telt, 2 * n, n)
        s[1:n, 1:n] = r * A + (1 / r^2) * B
        s[(n + 1):(2n), 1:n] = 3 * (M_κ * A) - (4 / r^3) * (M_μ * B)
        return s
    end

    inside = ntuple(N) do k
        (M_κ_k, M_μ_k) = layers[k]
        A_k, B_k = inside_amps[k]
        pack_state(radii[k], M_κ_k, M_μ_k, A_k, B_k)
    end
    s_matrix = pack_state(radii[N], M_κ_0, M_μ_0, A_M, B_M)
    return inside, s_matrix
end

# =============================================================================
#  Shear (Y₂-harmonic) ALV recurrence — 4n × 4n state vector.
#
#  The deviatoric problem in an isotropic ALV layer has the same four
#  fundamental modes as in elasticity (radial dependencies r, r³, 1/r⁴,
#  1/r²) — only the *amplitude* of each mode and the local moduli κ, μ
#  become Volterra n×n matrices.  We adopt **time-major** indexing for
#  the (4n × 4n) fundamental matrix so it is block-lower-triangular with
#  4×4 diagonal blocks, allowing `volterra_inverse(_; block_size = 4)`
#  to invert it via block forward-substitution.
#
#  Why the elastic modes hold for an aging layer: the r and 1/r⁴ modes are
#  gradients of harmonic functions; the r³ and 1/r² modes come from the
#  harmonic vector of Papkovich–Neuber and carry the ratio μ^{-1∘}∘k, which
#  is ⅔ (H + ν^R)∘(H − 2ν^R)^{-1∘}, a function of the single Poisson kernel
#  ν^R (docs: theory/papkovich_neuber_alv.md, theory/viscoelasticity.md §6).
#  Hence the inverse of μ stays on the left in `_shear_mode_operators_alv`.
#
#  Reference : herve1993 (elastic) ; honorioIJSS2017 ALV
#  generalization ; ECHOES manual ch07 §"Layered sphere ALV".
# =============================================================================

"""
    _shear_mode_operators_alv(M_κ, M_μ) -> (U₂, W₂, U₄)

The three Volterra ratios of the displacement rows of the ``Y_2`` fundamental
matrix [`_shear_M_matrix_alv`](@ref), the inverse of ``\\widetilde{\\mu}`` on the left:
``U_2 = 6\\,\\widetilde{\\mu}^{-1^{\\circ}}\\circ(3\\widetilde{k} - 2\\widetilde{\\mu})`` and
``W_2 = \\widetilde{\\mu}^{-1^{\\circ}}\\circ(15\\widetilde{k} + 11\\widetilde{\\mu})`` for mode 2
(``U = U_2 r^3``, ``W = W_2 r^3``), and
``U_4 = 3\\,\\widetilde{\\mu}^{-1^{\\circ}}\\circ(\\widetilde{k} + \\widetilde{\\mu})`` for mode 4
(``U = U_4/r^2``, ``W = 1/r^2``). The other entries of those rows are numbers:
``(U, W) = (2r, r)`` for mode 1 and ``(3, -1)/r^4`` for mode 3.
"""
_shear_mode_operators_alv(M_κ::AbstractMatrix, M_μ::AbstractMatrix) = (
    6 .* volterra_left_divide(M_μ, 3 .* M_κ .- 2 .* M_μ; block_size = 1),
    volterra_left_divide(M_μ, 15 .* M_κ .+ 11 .* M_μ; block_size = 1),
    3 .* volterra_left_divide(M_μ, M_κ .+ M_μ; block_size = 1),
)

"""
    _shear_M_matrix_alv(r, M_κ, M_μ, n) -> Matrix{T}  (4n × 4n, time-major)

ALV fundamental matrix for the deviatoric ``Y_2`` harmonic.  The state
vector is ``(U, W, \\sigma_{rr}, \\sigma_{r\\theta})`` carrying the **physical** traction
amplitudes, exactly as in the elastic `LayeredSpheres._shear_M_matrix`:
rows 3 and 4 are polynomials in ``(\\widetilde{k}, \\widetilde{\\mu})`` (the Volterra
moduli `M_κ`, `M_μ`) — ``\\mathbf{M}_{31} = 4\\widetilde{\\mu}``,
``\\mathbf{M}_{44} = 3\\widetilde{k}/r^3`` — and are continuous across a perfect
interface, which is why a perfect interface is the identity
(`_across_interface_alv`) and needs no modulus conversion.

Block for block this is the elastic matrix with the scalar ``x = k/\\mu``
replaced by the Volterra ratio ``\\widetilde{\\mu}^{-1^{\\circ}}\\circ\\widetilde{k}`` applied **on the
left**.  That inverse appears in three entries of the ``U``/``W`` rows
(``\\mathbf{M}_{12}``, ``\\mathbf{M}_{22}``, ``\\mathbf{M}_{14}``), each formed by
[`volterra_left_divide`](@ref)`(M_μ, …)` rather than by materializing
``\\widetilde{\\mu}^{-1^{\\circ}}``.  A layer with a vanishing shear modulus is therefore
**not** admissible here: `volterra_left_divide` requires
``[\\widetilde{\\mu}]_{tt} \\ne 0`` at every time step.

Each scalar entry of the elastic ``4\\times 4`` matrix becomes an ``n\\times n``
Volterra matrix; entries are arranged in **time-major** layout
(row ``4(t-1) + i``, col ``4(s-1) + j`` carries the ``(t, s)`` Volterra
entry of the ``(i, j)`` block), so the resulting ``4n\\times 4n`` matrix is
block-lower-triangular with ``4\\times 4`` diagonal blocks.
"""
function _shear_M_matrix_alv(
        r::Real, M_κ::AbstractMatrix, M_μ::AbstractMatrix,
        n::Int
    )
    T = promote_type(eltype(M_κ), eltype(M_μ))
    Tr = T(r)
    r² = Tr * Tr
    r³ = r² * Tr
    inv_r² = one(T) / r²
    inv_r³ = inv_r² / Tr
    inv_r⁴ = inv_r² * inv_r²
    inv_r⁵ = inv_r⁴ / Tr
    Id = Matrix{T}(I, n, n)
    Mκ = Matrix{T}(M_κ); Mμ = Matrix{T}(M_μ)
    # σ-form fundamental matrix (state vector (U, V, σ_rr, σ_rθ)) in the
    # **Christensen–Lo (SymPy) convention** — same form as the elastic
    # state-space recurrence in `LayeredSpheres/shear_recurrence.jl`.
    # Mode-2 and mode-4 entries in the U row pick up `μ^{-1}` on the LEFT
    # (natural form from the Lamé operator) — the only Volterra inverse
    # of `μ`; rows 3 and 4 are clean polynomials in `(κ, μ)`.
    #
    # The closed-form inverse in `_shear_M_inverse_alv` derives from the
    # ECHOES C++ formula via the diagonal conjugation
    #   `M_C++ = D_row · M_Christ–Lo · D_col`
    # with `D_row = diag(1/2, 1, 1/2, 1)`, `D_col = diag(1, 1, 2, 2)`.

    blocks = Array{Matrix{T}, 2}(undef, 4, 4)
    U₂, W₂, U₄ = _shear_mode_operators_alv(Mκ, Mμ)

    # Mode 1 — uniform deviatoric strain. (U, V) = (2r, r).
    blocks[1, 1] = (2 * Tr) * Id
    blocks[2, 1] = Tr * Id
    blocks[3, 1] = 4 * Mμ
    blocks[4, 1] = 2 * Mμ

    # Mode 2 — r³ profile.  α₂ = 6(3x − 2), γ₂ = 15x + 11 with x = κ/μ.
    blocks[1, 2] = r³ * U₂
    blocks[2, 2] = r³ * W₂
    blocks[3, 2] = r² * (12 .* Mμ .- 18 .* Mκ)         # 6(2μ − 3κ) r²
    blocks[4, 2] = r² * (48 .* Mκ .+ 10 .* Mμ)         # 2(24κ + 5μ) r²

    # Mode 3 — 1/r⁴ profile. (U, V) = (3, -1).
    blocks[1, 3] = 3 * inv_r⁴ * Id
    blocks[2, 3] = -inv_r⁴ * Id
    blocks[3, 3] = -24 * inv_r⁵ * Mμ
    blocks[4, 3] = 8 * inv_r⁵ * Mμ

    # Mode 4 — 1/r² profile. α₄ = 3(x + 1).
    blocks[1, 4] = inv_r² * U₄
    blocks[2, 4] = inv_r² * Id
    blocks[3, 4] = -2 * inv_r³ * (9 .* Mκ .+ 4 .* Mμ)
    blocks[4, 4] = 3 * inv_r³ * Mκ

    return _assemble_4n_time_major(blocks, n)
end

# ── Shear (4n × 4n, time-major) ALV interface transfer matrices ────────────
#
# State (time-major) : at row (t-1)·4 + i, the i-th component
# (U, V, σ_rr, σ_rθ) at time t.  Mirror of
# `LayeredSpheres._shear_interface_T` with each entry of the elastic
# 4×4 jump matrix promoted to a Volterra n × n block. The parameters being
# constant in time, the resulting (4n × 4n) is block-diagonal in the 4×4
# sense.

# Helper: assemble a `(4n × 4n)` time-major block-lower-triangular
# matrix from a 4×4 array of (n × n) Volterra blocks.  Off-diagonal
# 4×4 blocks (between modes/state-components) sit on the **diagonal**
# in time; the within-block n×n Volterra structure handles the time
# coupling.
function _assemble_4n_time_major(
        blocks::AbstractArray{<:AbstractMatrix, 2},
        n::Int
    )
    return _time_major(blocks, n)
end

# A b×b grid of causal n×n Volterra blocks as one (bn × bn) time-major matrix:
# entry (t, s) of block (i, j) goes to row b(t-1)+i, column b(s-1)+j, and only
# its causal part t ≥ s is kept. That is the block matrix of the grid with its
# rows and columns permuted from component-major to time-major order.
function _time_major(blocks::AbstractMatrix{<:AbstractMatrix}, n::Int)
    b = size(blocks, 1)
    grid = reduce(vcat, [reduce(hcat, [tril(blocks[i, j]) for j in 1:b]) for i in 1:b])
    p = vec([(i - 1) * n + t for i in 1:b, t in 1:n])
    return grid[p, p]
end

# The shear states `sa`, `sb` carried across the interface `intf`, of transfer
# matrix `_shear_interface_T_alv(intf, args...)`. `PerfectInterface` is the
# identity jump on (U, V, σ_rr, σ_rθ): no `(4n×4n)` identity is built, and no
# product that reduces to a no-op is paid for.
_across_interface_alv(::PerfectInterface, sa, sb, args...) = (sa, sb)
function _across_interface_alv(intf, sa, sb, args...)
    T_intf = _shear_interface_T_alv(intf, args...)
    return T_intf * sa, T_intf * sb
end

"""
    _shear_interface_T_alv(intf, M_κ, M_μ, r, times, n) -> Matrix{T}

``4n\\times 4n`` jump matrix for the **shear** (``Y_2``-harmonic) ALV state at
the interface of type `intf` located at radius ``r``.  Time-major
layout, block-lower-triangular with ``4\\times 4`` diagonal blocks.

The interface parameters being constant in time, the ``4n\\times 4n`` matrix is
block-diagonal in the ``4\\times 4`` sense: the diagonal blocks repeat the elastic
``4\\times 4`` jump for every time step.
"""
function _shear_interface_T_alv(
        intf::SpringInterface,
        M_κ_a, M_μ_a, M_κ_b, M_μ_b,
        r, times::AbstractVector, n::Int
    )
    M_kn = _iface_param_volterra(intf.sn, times, n)   # stored COMPLIANCE
    M_kt = _iface_param_volterra(intf.st, times, n)   # stored COMPLIANCE
    T = promote_type(
        eltype(M_μ_a), eltype(M_μ_b),
        eltype(M_kn), eltype(M_kt)
    )
    Id = Matrix{T}(I, n, n)
    Z = zeros(T, n, n)
    blocks = fill(Z, 4, 4)
    blocks[1, 1] = Id
    blocks[2, 2] = Id
    blocks[3, 3] = Id
    blocks[4, 4] = Id
    # σ-state: U⁺ = U⁻ + σ_rr⁻/kn ; V⁺ = V⁻ + σ_rθ⁻/kt (blocks are compliances).
    blocks[1, 3] = T.(M_kn)
    blocks[2, 4] = T.(M_kt)
    return _assemble_4n_time_major(blocks, n)
end

function _shear_interface_T_alv(
        intf::MembraneInterface,
        M_κ_a, M_μ_a, M_κ_b, M_μ_b,
        r, times::AbstractVector, n::Int
    )
    M_κs = _iface_param_volterra(intf.κs, times, n)
    M_μs = _iface_param_volterra(intf.μs, times, n)
    T = promote_type(
        eltype(M_μ_a), eltype(M_μ_b),
        eltype(M_κs), eltype(M_μs)
    )
    Id = Matrix{T}(I, n, n)
    Z = zeros(T, n, n)
    inv_r² = one(T) / T(r * r)
    blocks = fill(Z, 4, 4)
    blocks[1, 1] = Id
    blocks[2, 2] = Id
    blocks[3, 3] = Id
    blocks[4, 4] = Id
    # Gurtin–Murdoch surface-elasticity Y₂ traction jump — identical to the
    # elastic `_shear_interface_T(::MembraneInterface, ...)` (same
    # Christensen–Lo state convention, so the coefficients carry over
    # verbatim).  Derived symbolically from `[σ·n] = −divₛσˢ` and validated
    # to machine precision against Echoes' `DUALDISC` (`κs = λs + μs`):
    #   σ_rr⁺ = σ_rr⁻ + ( 4κs U − 12κs W) / r²
    #   σ_rθ⁺ = σ_rθ⁻ + (−2κs U + (6κs + 4μs) W) / r²
    blocks[3, 1] = 4 * inv_r² .* T.(M_κs)
    blocks[3, 2] = -12 * inv_r² .* T.(M_κs)
    blocks[4, 1] = -2 * inv_r² .* T.(M_κs)
    blocks[4, 2] = inv_r² .* (6 .* T.(M_κs) .+ 4 .* T.(M_μs))
    return _assemble_4n_time_major(blocks, n)
end

"""
    _shear_M_inverse_alv(r, M_κ, M_μ, n) -> Matrix{T}    (4n × 4n)

Closed-form ``\\mathbf{M}(r; k, \\mu)^{-1^{\\circ}}`` for the σ-form deviatoric (``Y_2``)
fundamental matrix.  Mirrors the reference C++ `set_visco_inv_matrix_dev`
formula.  The only ``n\\times n`` Volterra
inverses required are ``U = (3k + 4\\mu)^{-1^{\\circ}}`` and ``\\mu^{-1^{\\circ}}`` — both
guaranteed regular for any non-vacuum modulus.  This avoids inverting
the full ``4\\times 4`` diagonal block of ``\\mathbf{M}(r)``, whose `det` collapses with
``\\mu \\to 0`` (soft phases, step-activated layers).
"""
function _shear_M_inverse_alv(
        r::Real, M_κ::AbstractMatrix, M_μ::AbstractMatrix,
        n::Int
    )
    T = promote_type(eltype(M_κ), eltype(M_μ))
    Tr = T(r)
    R² = Tr * Tr
    R³ = R² * Tr
    R⁴ = R³ * Tr
    R⁵ = R⁴ * Tr
    Mκ = Matrix{T}(M_κ); Mμ = Matrix{T}(M_μ)
    # n × n Volterra inverses (the only ones needed).
    U = volterra_inverse(3 .* Mκ .+ 4 .* Mμ; block_size = 1)
    invMμ = volterra_inverse(Mμ; block_size = 1)
    # Composite combinations (all with the inverse on the LEFT, matching
    # the C++ `mult_array(U, ...)` convention).
    k9mu4 = 9 .* Mκ .+ 4 .* Mμ
    k3mmu2 = 3 .* Mκ .- 2 .* Mμ
    k15mu11 = 15 .* Mκ .+ 11 .* Mμ
    k24mu5 = 24 .* Mκ .+ 5 .* Mμ
    kmu = Mκ .+ Mμ
    Uk = U * Mκ
    Uk9mu4 = U * k9mu4
    Uk3mmu2 = U * k3mmu2
    Uk15mu11 = U * k15mu11
    Uk24mu5 = U * k24mu5
    Uμ = U * Mμ
    U_kmu_invμ = U * (kmu * invMμ)
    U_k3mmu2_invμ = U * (k3mmu2 * invMμ)
    U_k15mu11_invμ = U * (k15mu11 * invMμ)

    # ECHOES C++ closed-form M^{-1} (Christensen–Lo derivative).
    blocks_cpp = Array{Matrix{T}, 2}(undef, 4, 4)
    one70 = T(1 // 70)
    blocks_cpp[1, 1] = one70 * (28 / Tr) * Uk9mu4
    blocks_cpp[1, 2] = one70 * (-126 / Tr) * Uk
    blocks_cpp[1, 3] = one70 * 42 * U_kmu_invμ
    blocks_cpp[1, 4] = one70 * 42 * U
    blocks_cpp[2, 1] = one70 * (-16 / R³) * Uμ
    blocks_cpp[2, 2] = one70 * (16 / R³) * Uμ
    blocks_cpp[2, 3] = one70 * (-2 / R²) * U
    blocks_cpp[2, 4] = one70 * (2 / R²) * U
    blocks_cpp[3, 1] = one70 * (2 * R⁴) * Uk3mmu2
    blocks_cpp[3, 2] = one70 * (-2 * R⁴) * Uk24mu5
    blocks_cpp[3, 3] = one70 * (2 * R⁵) * U_k3mmu2_invμ
    blocks_cpp[3, 4] = one70 * R⁵ * U_k15mu11_invμ
    blocks_cpp[4, 1] = one70 * (28 * R²) * Uμ
    blocks_cpp[4, 2] = one70 * (42 * R²) * Uμ
    blocks_cpp[4, 3] = one70 * (-14 * R³) * U
    blocks_cpp[4, 4] = one70 * (-21 * R³) * U

    # Conjugate to the Christensen–Lo / SymPy convention used throughout
    # `_shear_M_matrix_alv` (and by the elastic state-space recurrence):
    #     M_C++ = D_row · M_CL · D_col,  with
    #     D_row = diag(1/2, 1, 1/2, 1),  D_col = diag(1, 1, 2, 2),
    # ⇒   M_CL^{-1} = D_col · M_C++^{-1} · D_row.
    # Per-(i,j) block scaling: factor[i, j] = D_col[i] · D_row[j].
    D_row = (T(1 // 2), T(1), T(1 // 2), T(1))
    D_col = (T(1), T(1), T(2), T(2))
    blocks = [(D_col[i] * D_row[j]) .* blocks_cpp[i, j] for i in 1:4, j in 1:4]
    return _assemble_4n_time_major(blocks, n)
end

"""
    _shear_layer_transfer_alv(r_out, r_in, M_κ, M_μ, n) -> Matrix{T}

``4n\\times 4n`` intra-layer field-to-field transfer
``\\mathbf{S}(r_{\\mathrm{out}}) = \\mathbf{T}\\,\\mathbf{S}(r_{\\mathrm{in}})`` for the deviatoric (``Y_2``) problem in an ALV
layer with Volterra moduli `(M_κ, M_μ)`.  Uses the closed-form
[`_shear_M_inverse_alv`](@ref) so the only Volterra inverses are the
``n\\times n`` ``(3k + 4\\mu)^{-1^{\\circ}}`` and ``\\mu^{-1^{\\circ}}`` — the dense ``\\mathbf{M}(r; k, \\mu)^{-1^{\\circ}}``
is never formed (its ``4\\times 4`` diagonal blocks collapse for soft phases).
"""
function _shear_layer_transfer_alv(
        r_out::Real, r_in::Real,
        M_κ::AbstractMatrix, M_μ::AbstractMatrix,
        n::Int
    )
    M_out = _shear_M_matrix_alv(r_out, M_κ, M_μ, n)
    M_in_inv = _shear_M_inverse_alv(r_in, M_κ, M_μ, n)
    return M_out * M_in_inv
end

"""
    _shear_seed_states_alv(r_1, M_κ_1, M_μ_1, n) -> (probe_a, probe_b)

Two ``4n\\times n`` probe state matrices at ``r = r_1^-`` corresponding to
amplitudes ``(a, b) = (\\mathbb 1_n, 0)`` and ``(0, \\mathbb 1_n)`` in the core layer (with
the singular amplitudes ``c = d = 0`` enforced by finiteness at the
origin).  Each probe is the appropriate "block column" of
``\\mathbf{M}(r_1; \\widetilde{k}_1, \\widetilde{\\mu}_1)`` extracted in time-major form, with
``\\widetilde{k}_1``, ``\\widetilde{\\mu}_1`` the core Volterra moduli `M_κ_1`, `M_μ_1`.
"""
function _shear_seed_states_alv(
        r_1::Real,
        M_κ_1::AbstractMatrix, M_μ_1::AbstractMatrix,
        n::Int
    )
    M_1 = _shear_M_matrix_alv(r_1, M_κ_1, M_μ_1, n)
    # In time-major form, mode-j columns are at positions j, 4+j, 8+j, …
    probe_a = Matrix(M_1[:, 1:4:end])
    probe_b = Matrix(M_1[:, 2:4:end])
    return probe_a, probe_b
end

"""
    _shear_amplitudes_alv(r, M_κ, M_μ, n, state) -> (a, b, c, d)

Given a ``4n\\times m`` state matrix in time-major layout and the Volterra
moduli of the layer at radius ``r``, solve ``\\mathbf{M}(r)\\,\\mathbf{x}`` = `state` with
the closed-form inverse [`_shear_M_inverse_alv`](@ref) (its only ``n\\times n``
Volterra inverses are those of ``3k + 4\\mu`` and ``\\mu``) and return the
``n\\times m`` amplitude blocks of the four modes.
"""
function _shear_amplitudes_alv(
        r::Real, M_κ::AbstractMatrix, M_μ::AbstractMatrix,
        n::Int, state::AbstractMatrix
    )
    amp = _shear_M_inverse_alv(r, M_κ, M_μ, n) * state     # (4n × m)
    # Mode j at every time: row j of each 4-block.
    return ntuple(j -> amp[j:4:(4n), :], Val(4))
end

"""
    _shear_amp_blocks_alv(r, M_κ, M_μ, n, state) -> (a, b)

The amplitudes of the two regular modes of [`_shear_amplitudes_alv`](@ref):
what the concentration of a layer and the normalization on the matrix side
read.
"""
_shear_amp_blocks_alv(r::Real, M_κ::AbstractMatrix, M_μ::AbstractMatrix, n::Int, state::AbstractMatrix) =
    _shear_amplitudes_alv(r, M_κ, M_μ, n, state)[1:2]

"""
    _shear_solve_far_field_alv(a_a, a_b, b_a, b_b, n) -> (λ_a, λ_b)

Solve the ``2n\\times 2n`` Volterra block system

```math
\\begin{aligned}
a_a\\circ\\lambda_a + a_b\\circ\\lambda_b &= \\mathbb 1_n,\\\\
b_a\\circ\\lambda_a + b_b\\circ\\lambda_b &= 0,
\\end{aligned}
```

for the two ``n\\times n`` Volterra matrices ``\\lambda_a``, ``\\lambda_b`` that combine the two
probes so the matrix-side amplitudes match unit far-field
``(a, b) = (\\mathbb 1_n, 0)``.  Built as a single time-major
`block_size = 2` Volterra inversion.
"""
function _shear_solve_far_field_alv(
        a_a::AbstractMatrix, a_b::AbstractMatrix,
        b_a::AbstractMatrix, b_b::AbstractMatrix,
        n::Int
    )
    M_sys = _time_major(reshape([a_a, b_a, a_b, b_b], 2, 2), n)   # the grid [a_a a_b; b_a b_b]
    T = eltype(M_sys)
    # The right-hand side (𝟙ₙ; 0) in time-major order, and the solution read
    # back the same way.
    rhs = zeros(T, 2 * n, n)
    rhs[1:2:(2n), :] = Matrix{T}(I, n, n)
    λ = volterra_inverse(M_sys; block_size = 2) * rhs  # (2n × n)
    return λ[1:2:(2n), :], λ[2:2:(2n), :]
end

# ── Forward propagation of the two probes through the layers ────────────────

"""
    _shear_state_seq_alv(sphere, layers, times)
        -> (inside_a, inside_b, s_a, s_b)

Forward-propagate the two deviatoric probe states from the core
outward through every layer (perfect interfaces only).  Returns one
``4n\\times n`` matrix per layer at ``r_k^-`` (just inside the ``k``-th
interface) plus the matrix-side states `s_a`, `s_b` at ``r_N^+``.

`layers` must be the same `(M_κ_k, M_μ_k)` tuple produced by
`_bulk_layer_moduli_alv`.

`layers` is annotated `Tuple`, NOT `NTuple{N, <:Tuple}`: `NTuple` requires
every element to have the *same* type, and `_bulk_layer_moduli_alv` builds it
with `ntuple`, so differentiating with respect to ONE layer's modulus yields a
heterogeneous tuple (that layer's blocks `Dual`, the others `Float64`) which
the `NTuple` signature rejects outright.
"""
function _shear_state_seq_alv(
        sphere::LayeredSphere{T, N},
        layers::Tuple,
        M_κ_0, M_μ_0,
        times::AbstractVector{<:Real}
    ) where {T, N}
    n = length(times)
    radii = sphere.radii

    M_κ_1, M_μ_1 = layers[1]
    sa, sb = _shear_seed_states_alv(radii[1], M_κ_1, M_μ_1, n)

    # The propagated state picks up the eltype of every layer it crosses, so
    # the seed's own eltype (layer 1) is only a floor — a `Dual` in any OUTER
    # layer, or in the matrix reference, widens `sa` / `sb` further down the
    # loop.  Type the containers from the promotion over all of them.
    T_state = promote_type(
        eltype(sa), eltype(sb), eltype(M_κ_0), eltype(M_μ_0),
        interfaces_eltype(sphere.interfaces),
        (eltype(m) for lay in layers for m in lay)...
    )
    inside_a = Vector{Matrix{T_state}}(undef, N)
    inside_b = Vector{Matrix{T_state}}(undef, N)
    @inbounds for k in 1:N
        inside_a[k] = sa
        inside_b[k] = sb
        intf = layer_interface(sphere, k)
        (M_κ_a, M_μ_a) = layers[k]
        if k < N
            (M_κ_b, M_μ_b) = layers[k + 1]
        else
            (M_κ_b, M_μ_b) = (M_κ_0, M_μ_0)
        end
        sa, sb = _across_interface_alv(
            intf, sa, sb, M_κ_a, M_μ_a, M_κ_b, M_μ_b, radii[k], times, n
        )
        if k < N
            T_layer = _shear_layer_transfer_alv(
                radii[k + 1], radii[k],
                M_κ_b, M_μ_b, n
            )
            sa = T_layer * sa
            sb = T_layer * sb
        end
    end
    return inside_a, inside_b, sa, sb
end

"""
    _shear_unit_states_alv(sphere, layers, M_κ_0, M_μ_0, times) -> (inside, outside)

The deviatoric states ``(U, W, \\sigma_{rr}, \\sigma_{r\\theta})`` per unit remote
deviatoric strain history: `inside[k]` (``4n\\times n``, time-major) just inside
``r_k``, and `outside` on the matrix side of ``r_N``. The two probes of
[`_shear_state_seq_alv`](@ref) are combined by the Volterra matrices
``\\lambda_a``, ``\\lambda_b`` applied **on the right**, which set the matrix-side
amplitudes to ``(a, b) = (\\mathbb 1_n, 0)``.
"""
function _shear_unit_states_alv(
        sphere::LayeredSphere{T, N}, layers::Tuple, M_κ_0, M_μ_0,
        times::AbstractVector{<:Real}
    ) where {T, N}
    n = length(times)
    inside_a, inside_b, s_a, s_b = _shear_state_seq_alv(sphere, layers, M_κ_0, M_μ_0, times)
    # The closed-form `M(r_N)^{-1}` is the same for both probes: one call on
    # their concatenation.
    a_ab, b_ab = _shear_amp_blocks_alv(sphere.radii[N], M_κ_0, M_μ_0, n, hcat(s_a, s_b))
    λ_a, λ_b = _shear_solve_far_field_alv(
        a_ab[:, 1:n], a_ab[:, (n + 1):(2n)],
        b_ab[:, 1:n], b_ab[:, (n + 1):(2n)], n
    )
    return [inside_a[k] * λ_a + inside_b[k] * λ_b for k in 1:N], s_a * λ_a + s_b * λ_b
end

"""
    shear_concentration_alv(sphere, C0_law, times) -> NTuple{N, Matrix}

Per-layer deviatoric ALV concentration matrices ``\\beta_k(t,t')`` (``n\\times n``
each), defined by ``\\langle\\varepsilon_{\\mathrm{d}}\\rangle_k = \\beta_k\\circ\\varepsilon_{\\mathrm{d}}^{\\infty}`` in the Volterra
sense — the ``n\\times n`` Volterra matrix that maps a unit deviatoric remote
strain to the volume-averaged deviatoric strain in layer ``k``.

The ``Y_2``-harmonic recurrence uses a ``4n\\times 4n`` time-major fundamental
matrix per layer, two probe states with seed ``(a, b) = (\\mathbb 1, 0)`` and
``(0, \\mathbb 1)`` propagated outward, and a final ``2n\\times 2n`` Volterra solve
that picks the linear combination matching unit far-field
``(a_{N+1}, b_{N+1}) = (\\mathbb 1, 0)``.  Per-layer ``\\beta_k`` is the mode-1
amplitude block extracted from the combined inside state.

Reference : ECHOES manual ch07 §"n-layer ALV shear recurrence" ;
[herve1993](@citet) generalized to ALV as in [honorioIJSS2017](@cite).
"""
function shear_concentration_alv(
        sphere::LayeredSphere{T, N},
        C0_law::_LayerReference,
        times::AbstractVector{<:Real}
    ) where {T, N}
    n = length(times)
    layers, M_κ_0, M_μ_0 = _bulk_layer_moduli_alv(sphere, C0_law, times)

    inside, _ = _shear_unit_states_alv(sphere, layers, M_κ_0, M_μ_0, times)
    radii = sphere.radii

    return ntuple(N) do k
        (M_κ_k, M_μ_k) = layers[k]
        a_k, b_k = _shear_amp_blocks_alv(radii[k], M_κ_k, M_μ_k, n, inside[k])
        # Layer bounds (innermost layer has r_a = 0).
        r_a = (k == 1) ? zero(eltype(radii)) : radii[k - 1]
        r_b = radii[k]
        # Mode-2 contribution to the layer-volume-averaged deviatoric strain.
        # `(21/5) · μ^{-vol} · (3κ + μ) · (r_b⁵ − r_a⁵)/(r_b³ − r_a³)`
        # (Christensen–Lo mode-2 angular integral with the C++ mode
        # normalization in `_shear_M_matrix_alv`).
        geom = (r_b^5 - r_a^5) / (r_b^3 - r_a^3)
        F_k = (21 / 5) * geom * volterra_left_divide(
            M_μ_k, 3 .* M_κ_k .+ M_μ_k;
            block_size = 1
        )
        a_k .+ F_k * b_k
    end
end

# =============================================================================
#  Public ALV-contribution / concentration assembly for the layered sphere.
#
#  The combination of bulk α_k and shear β_k concentration matrices into
#  isotropic 6n×6n strain-strain concentration and stiffness contribution
#  tensors mirrors the elastic helpers in `LayeredSpheres.jl`:
#     A_conc = α 𝕁 + β 𝕂                (mean strain-strain in the sphere)
#     N     = Σ_k f_k (C_k − C_0) ∘ A_k  (size-independent contribution).
# =============================================================================

# The interfaces a whole sphere owns — the inner ones, and the outer one when
# `external` — and those a layer is given: its outer boundary when `external`,
# its inner one when `internal` (the core has none).
_sphere_interfaces(sphere::LayeredSphere, external::Bool) = 1:(layer_count(sphere) - !external)
_layer_interfaces(layer::Int, external::Bool, internal::Bool) =
    [k for (k, on) in ((layer - 1, internal && layer > 1), (layer, external)) if on]

_check_alv_layer(sphere::LayeredSphere, layer::Int) =
    1 ≤ layer ≤ layer_count(sphere) || throw(BoundsError(sphere, layer))

"""
    _strain_jump_terms_alv(sphere, C0_law, times, interfaces) -> (Δα, Δβ)

ALV counterpart of the elastic `LayeredSpheres._strain_jump_terms`: the
``n\\times n`` Volterra blocks the displacement jumps across the
[`SpringInterface`](@ref)s among `interfaces` add to the average strain of the
whole sphere, on ``\\mathbb J`` and ``\\mathbb K``,

```math
\\Delta\\alpha = \\sum_k \\frac{r_k^2}{R^3}\\,[\\![u_r]\\!]_k\\circ A_\\infty^{-1^{\\circ}},
\\qquad
\\Delta\\beta = \\sum_k \\frac{r_k^2}{5R^3}\\,\\big([\\![U]\\!]_k + 3[\\![W]\\!]_k\\big).
```

Each jump is ``(\\mathbf J - \\mathbb 1)\\,\\mathbf s`` read on the displacement rows.
Divided by the volume fraction of a layer, the same sums over its own
boundaries are what the jumps add to the average strain of that layer.
"""
function _strain_jump_terms_alv(
        sphere::LayeredSphere{T, N},
        C0_law::_LayerReference,
        times::AbstractVector{<:Real},
        interfaces,
    ) where {T, N}
    n = length(times)
    radii = sphere.radii
    R³ = radii[N]^3
    springs = [k for k in interfaces if LayeredSpheres._is_primal(layer_interface(sphere, k))]
    isempty(springs) && return (zeros(T, n, n), zeros(T, n, n))

    layers, M_κ_0, M_μ_0 = _bulk_layer_moduli_alv(sphere, C0_law, times)
    inside_amps, A_M, _ = bulk_amplitude_seq_alv(sphere, C0_law, times)
    A_M_inv = volterra_inverse(A_M; block_size = 1)
    inside, _ = _shear_unit_states_alv(sphere, layers, M_κ_0, M_μ_0, times)

    terms = map(springs) do k
        intf = layer_interface(sphere, k)
        r = radii[k]
        (M_κ_k, M_μ_k) = layers[k]
        (M_κ_b, M_μ_b) = k < N ? layers[k + 1] : (M_κ_0, M_μ_0)
        # Bulk: the (u_r; σ_rr) state on the inner side of r_k.
        A_k, B_k = inside_amps[k]
        S_b = vcat(r .* A_k .+ (1 / r^2) .* B_k, 3 .* (M_κ_k * A_k) .- (4 / r^3) .* (M_μ_k * B_k))
        J_b = _bulk_interface_T_alv(intf, M_κ_k, M_μ_k, r, times, n)
        ju = ((J_b - I) * S_b)[1:n, :]
        # Deviatoric: the time-major (U, W, σ_rr, σ_rθ) state, already at unit
        # remote deviatoric strain.
        J_s = _shear_interface_T_alv(intf, M_κ_k, M_μ_k, M_κ_b, M_μ_b, r, times, n)
        ΔS = (J_s - I) * inside[k]
        jU = ΔS[1:4:(4n), :]
        jW = ΔS[2:4:(4n), :]
        (r^2 / R³) .* (ju * A_M_inv), (r^2 / (5 * R³)) .* (jU .+ 3 .* jW)
    end
    return sum(first, terms), sum(last, terms)
end

# The iso parameters (on 𝕁 and 𝕂) of the average strain of the whole sphere,
# `layer = nothing`, or of one layer, per unit remote strain history.
function _strain_params_alv(
        sphere::LayeredSphere{T, N}, C0_law::_LayerReference, times::AbstractVector{<:Real},
        ::Nothing, external::Bool, internal::Bool
    ) where {T, N}
    ref = _layer_kernels(sphere, C0_law, times)
    α_k = bulk_concentration_alv(sphere, ref, times)
    β_k = shear_concentration_alv(sphere, ref, times)
    f = ntuple(k -> layer_volume_fraction(sphere, k), Val(N))
    α_avg = sum(f[k] * α_k[k] for k in 1:N)
    β_avg = sum(f[k] * β_k[k] for k in 1:N)
    Δα, Δβ = _strain_jump_terms_alv(sphere, ref, times, _sphere_interfaces(sphere, external))
    return α_avg .+ Δα, β_avg .+ Δβ
end

function _strain_params_alv(
        sphere::LayeredSphere, C0_law::_LayerReference, times::AbstractVector{<:Real},
        layer::Int, external::Bool, internal::Bool
    )
    ref = _layer_kernels(sphere, C0_law, times)
    _check_alv_layer(sphere, layer)
    α = bulk_concentration_alv(sphere, ref, times)[layer]
    β = shear_concentration_alv(sphere, ref, times)[layer]
    Δα, Δβ = _strain_jump_terms_alv(
        sphere, ref, times, _layer_interfaces(layer, external, internal)
    )
    f = layer_volume_fraction(sphere, layer)
    return α .+ Δα ./ f, β .+ Δβ ./ f
end

# The elastic gradient (strain) concentration of the whole sphere, or of one
# layer: see the generic.
function _gradient_gradient_concentration_alv(
        ::Val{4}, sphere::LayeredSphere,
        C0_law::_LayerReference,
        times::AbstractVector{<:Real};
        layer::Union{Nothing, Int} = nothing, external::Bool = layer === nothing,
        internal::Bool = false,
    )
    return iso_blocks_from_params(_strain_params_alv(sphere, C0_law, times, layer, external, internal)...)
end

# Σ_k f_k (k̃_k − c k̃_0)∘α_k and Σ_k f_k (μ̃_k − c μ̃_0)∘β_k, each modulus on the
# left of the concentration it multiplies: the average stress of the layers
# (`contrast = false`) or their contribution against the reference (`true`).
function _layer_stress_sums_alv(
        sphere::LayeredSphere{T, N}, C0_law::_LayerReference, times::AbstractVector{<:Real},
        contrast::Bool
    ) where {T, N}
    layers, M_κ_0, M_μ_0 = _bulk_layer_moduli_alv(sphere, C0_law, times)
    α_k = bulk_concentration_alv(sphere, C0_law, times)
    β_k = shear_concentration_alv(sphere, C0_law, times)
    f = ntuple(k -> layer_volume_fraction(sphere, k), Val(N))
    # Summed, not accumulated into a buffer typed by the first layer: any layer
    # or fraction may carry a dual number.
    return sum(f[k] .* ((layers[k][1] .- contrast .* M_κ_0) * α_k[k]) for k in 1:N),
        sum(f[k] .* ((layers[k][2] .- contrast .* M_μ_0) * β_k[k]) for k in 1:N),
        M_κ_0, M_μ_0
end

# The elastic (stiffness) contribution of the whole sphere: see the generic.
function _property_contribution_alv(
        ::Val{4}, sphere::LayeredSphere,
        C0_law::_LayerReference,
        times::AbstractVector{<:Real};
        external::Bool = true,
    )
    ref = _layer_kernels(sphere, C0_law, times)
    N_bulk, N_shear, M_κ_0, M_μ_0 = _layer_stress_sums_alv(sphere, ref, times, true)
    a_surf, b_surf = _membrane_surface_stress_alv(sphere, ref, times; external)
    Δα, Δβ = _strain_jump_terms_alv(sphere, ref, times, _sphere_interfaces(sphere, external))
    return iso_blocks_from_params(
        3 .* N_bulk .+ a_surf .- 3 .* (M_κ_0 * Δα),
        2 .* N_shear .+ b_surf .- 2 .* (M_μ_0 * Δβ)
    )
end

# The average stress of the whole sphere, with the surface stress of its
# membranes, or of the material of one layer: see the generic.
function _flux_gradient_concentration_alv(
        ::Val{4}, sphere::LayeredSphere, C0_law::_LayerReference,
        times::AbstractVector{<:Real}, ::Nothing, external::Bool
    )
    ref = _layer_kernels(sphere, C0_law, times)
    S_bulk, S_shear, _, _ = _layer_stress_sums_alv(sphere, ref, times, false)
    a_surf, b_surf = _membrane_surface_stress_alv(sphere, ref, times; external)
    return iso_blocks_from_params(3 .* S_bulk .+ a_surf, 2 .* S_shear .+ b_surf)
end

function _flux_gradient_concentration_alv(
        ::Val{4}, sphere::LayeredSphere, C0_law::_LayerReference,
        times::AbstractVector{<:Real}, layer::Int, external::Bool
    )
    ref = _layer_kernels(sphere, C0_law, times)
    α, β = _strain_params_alv(sphere, ref, times, layer, false, false)
    M_κ, M_μ = _bulk_layer_moduli_alv(sphere, ref, times)[1][layer]
    return iso_blocks_from_params(3 .* (M_κ * α), 2 .* (M_μ * β))
end

"""
    property_contribution_alv_at(sphere::LayeredSphere, C_ref::AbstractMatrix, times)

Layered-sphere counterpart of
[`property_contribution_alv_at`](@ref MeanFieldHomogenization.Viscoelasticity.property_contribution_alv_at)
for cracks: the same size-independent ALV contribution, but against a
pre-discretized ``6n\\times 6n`` reference — the *running* effective medium
of the differential (or self-consistent) ODE rather than the matrix law.

The reference must be isotropic, as everywhere in the layered-sphere ALV
recurrences.
"""
function property_contribution_alv_at(
        sphere::LayeredSphere,
        C_ref::AbstractMatrix,
        times::AbstractVector{<:Real}
    )
    return property_contribution_alv(sphere, C_ref, times)
end

"""
    _membrane_surface_stress_alv(sphere, C0_law, times) -> (a_surf, b_surf)

ALV analog of `_membrane_surface_stress`: the Gurtin–Murdoch surface-stress
contribution of the dual ([`MembraneInterface`](@ref)) interfaces to the
volume-averaged stress of the layered sphere, as ``n\\times n`` Volterra blocks in
the bulk (``\\mathbb{J}``) and shear (``\\mathbb{K}``) parts.  The surface moduli ``(\\kappa^{\\mathrm s}, \\mu^{\\mathrm s})`` are
elastic (constant in time); they multiply the time-dependent interface
displacement amplitudes ``u_r(r)`` (bulk) and ``U(r)``, ``W(r)`` (shear).  See the
elastic derivation for the coefficients (bulk part `a_surf`, shear part `b_surf`)

```math
a^{\\mathrm{surf}} = \\frac{4\\kappa^{\\mathrm s}\\,u_r(r)\\,r}{R^3},
\\qquad
b^{\\mathrm{surf}} = \\frac{2}{5}\\,\\bigl(-\\kappa^{\\mathrm s}U + 3\\kappa^{\\mathrm s}W + 6\\mu^{\\mathrm s}W\\bigr)\\,\\frac{r}{R^3} .
```
"""
function _membrane_surface_stress_alv(
        sphere::LayeredSphere{T, N},
        C0_law::_LayerReference,
        times::AbstractVector{<:Real};
        external::Bool = true,
    ) where {T, N}
    n = length(times)
    radii = sphere.radii
    R³ = radii[N]^3

    membranes = [
        k for k in _sphere_interfaces(sphere, external) if LayeredSpheres._is_dual(layer_interface(sphere, k))
    ]
    isempty(membranes) && return (zeros(T, n, n), zeros(T, n, n))
    layers, M_κ_0, M_μ_0 = _bulk_layer_moduli_alv(sphere, C0_law, times)

    # Bulk displacement amplitudes u_r(r_k), normalized by the far-field A∞.
    inside_amps, A_M, _ = bulk_amplitude_seq_alv(sphere, C0_law, times)
    A_M_inv = volterra_inverse(A_M; block_size = 1)
    # Deviatoric interface displacement amplitudes (U, W)(r_k), per unit remote
    # deviatoric strain.
    inside, _ = _shear_unit_states_alv(sphere, layers, M_κ_0, M_μ_0, times)

    # Summed, not accumulated into a buffer typed by the amplitudes: a surface
    # modulus may carry a dual number.
    terms = map(membranes) do k
        intf = layer_interface(sphere, k)
        κs = intf.κs; μs = intf.μs
        r = radii[k]
        A_k, B_k = inside_amps[k]
        u_r = (r .* A_k .+ (1 / r^2) .* B_k) * A_M_inv     # normalized u_r(r_k)
        U, W = inside[k][1:4:(4n), :], inside[k][2:4:(4n), :]
        (4 * κs * r / R³) .* u_r, (r / R³) .* ((2 / 5) .* (-κs .* U .+ 3κs .* W .+ 6μs .* W))
    end
    return sum(first, terms), sum(last, terms)
end
