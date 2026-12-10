# =============================================================================
#  localfields.jl — POINTWISE reconstruction of the elastic and transport
#  fields inside and around an isotropic `N`-layer `LayeredSphere`, from
#  the per-region mode amplitudes of the state-vector recurrences
#  (`bulk_recurrence.jl`, `shear_recurrence.jl`, `conductivity.jl`).
#
#  Where the rest of the module stops at the volume-averaged concentration
#  tensors (`layer_gradient_average`, `gradient_gradient_concentration(…; layer)`), this
#  file gives the field AT A POINT — in any layer and in the surrounding
#  matrix — for an arbitrary remote loading.
#
#  Structure of the answer
#  -----------------------
#  Write `n = x/‖x‖`, `p = n⊗n`, `q = 𝟏 − p`.  The configuration is
#  invariant under every rotation about the center, so the pointwise
#  concentration tensor is TRANSVERSELY ISOTROPIC about `n`, with
#  coefficients depending on `r = ‖x‖` alone, and it carries NO major
#  symmetry.  That is exactly `TensND.TensTI{4,T,6}` (Walpole basis
#  `W₁…W₆`), so `𝔸(x)` is six scalars plus an axis, never an 81-component
#  array, and every product below stays inside the closed-form Walpole
#  algebra.
#
#  Elasticity.  Splitting `ε∞ = (tr ε∞/3) 𝟏 + ε∞ᵈ`:
#
#   * spherical part (Y₀) — `u = f(r) n`, `f = Ã r + B̃/r²`, giving
#     `ε = f′ p + (f/r) q` and
#         𝔸_bulk = (1/3)[(Ã − 2B̃/r³) p⊗𝟏 + (Ã + B̃/r³) q⊗𝟏] ;
#
#   * deviatoric part (Y₂) — the general, NON-axisymmetric ℓ=2 solution is
#         u = g(r) (ε∞ᵈ·n) + h(r) (n·ε∞ᵈ·n) n ,
#     which reduces to the module's `u_r = U P₂(cosθ)`, `u_θ = W dP₂/dθ`
#     convention through `U = 2(g+h)`, `W = g`.  Differentiating with
#     `∂n_i/∂x_j = (δ_ij − n_i n_j)/r` gives, with `s = n·ε∞ᵈ·n`,
#         ε = (g/r) ε∞ᵈ + G₂ (ε∞ᵈ·n ⊗ n)ˢ + G₃ s p + G₄ s 𝟏 ,
#         G₂ = g′ − g/r + 2h/r,  G₃ = h′ − 3h/r,  G₄ = h/r .
#
#  In the Walpole basis (`𝕀 = W₁+W₂+W₅+W₆`, `(ε·n⊗n)ˢ = (W₁+W₆/2):ε`,
#  `p⊗𝟏 = W₁+√2W₃`, `q⊗𝟏 = 2W₂+√2W₄`):
#
#      ℓ(𝔸_dev)  = (g/r + G₂+G₃+G₄, g/r, 0, √2 G₄, g/r, g/r + G₂/2)
#      ℓ(𝔸_bulk) = (P, 2Q, √2 P, √2 Q, 0, 0),  P = (Ã−2B̃/r³)/3,
#                                              Q = (Ã+B̃/r³)/3
#      𝔸(x) = 𝔸_bulk + 𝔸_dev ⊡ 𝕂 .
#
#  Consistency with the averaged path.  Averaging `𝔸(x)` over directions
#  gives `Ã_k 𝕁 + β_local(r) 𝕂` with
#  `β_local = (2/3)(g/r) + g′/3 + 2h′/15 + (4/15)(h/r)`; modes 3 and 4
#  contribute zero POINTWISE, mode 1 contributes `a`, and mode 2
#  contributes `7 b r² (3κ+μ)/μ`, whose shell average is exactly
#  `_layer_avg_dev_shear_factor`.  So the pointwise and averaged routes
#  reproduce `α_k` and `β_k` identically — `shell_concentration` below
#  exposes that identity, and the test suite pins it.
#
#  Transport (Y₁).  `T = f(r)(n·∇T∞)`, `f = Ã r + B̃/r²`, hence
#  `∇T = [f′ p + (f/r) q] · ∇T∞`, a 2nd-order TI tensor `TensTI{2}`.
#
#  Conventions
#  -----------
#  * Loading is normalized to a unit remote field: the recurrences already
#    solve for `A_∞ = 1` (bulk / transport) and `(a, b)_matrix = (1, 0)`
#    (shear), so no rescaling happens here.
#  * Results are expressed in the CANONICAL basis; the returned `TensTI`
#    carries its own axis `n`, so `components` gives canonical components.
#  * Region indexing follows `layer_index`: `1..N` for the layers, `N+1` for
#    the matrix.  Exactly ON an interface the field is genuinely
#    discontinuous (imperfect interfaces make even the displacement jump),
#    so every entry point takes a `side` keyword to say which limit is
#    meant.
# =============================================================================

# ── Region lookup ────────────────────────────────────────────────────────────

"""
    layer_index(sphere::LayeredSphere, r; side = :outer) -> Int

Index of the region containing the radius `r`: ``1, \\dots, N`` for the layers,
``N+1`` for the surrounding matrix.

Layer ``k`` occupies ``r_{k-1} \\le r < r_k``, so a radius strictly between two
interfaces is unambiguous.  **On** an interface ``r = r_k`` the field has two
different limits and `side` picks one:

- `side = :outer` (default) — the limit from above, ``r_k^+``: region ``k+1``,
  consistent with the half-open convention ``[r_{k-1}, r_k)`` used by
  [`layer_volume_fraction`](@ref) and by `LayeredSpheroids.layer_index`;
- `side = :inner` — the limit from below, ``r_k^-``: region ``k``.

The distinction is not cosmetic. Across a [`SpringInterface`](@ref) the
displacement jumps and across a [`MembraneInterface`](@ref) the traction
jumps, so `local_flux(…, r_k; side = :inner)` and `side = :outer` return
genuinely different tensors — that difference *is* the interface law, and
the test suite checks it against the prescribed jump.

Radii beyond ``r_N`` always give ``N+1``, whatever `side`.

A **symbolic** radius is refused rather than located.  `SymPyPythonCall.Sym` answers a
comparison it cannot decide with a plain `false` — `r ≥ 1.0` on a positive
symbol returns `Bool(false)`, not an error — so the loop below would silently
return layer 1 for any symbol.  Name the region explicitly instead: every
pointwise entry point takes a `layer` keyword.
"""
function layer_index(sphere::LayeredSphere{T, N}, r; side::Symbol = :outer) where {T, N}
    side === :outer || side === :inner ||
        throw(ArgumentError("layer_index: `side` must be :outer or :inner, got $(side)"))
    is_hard_numeric(typeof(r)) || throw(
        ArgumentError(
            "layer_index: a symbolic radius cannot be located by comparison " *
                "(got $(typeof(r))); name the region with `layer = k` instead " *
                "(1..$(N) for a layer, $(N + 1) for the matrix)"
        )
    )
    return _locate_region(sphere.radii, r, side)
end

# First region whose outer radius lies beyond `r`: `r_k^+` belongs to region
# k + 1 (`:outer`), `r_k^-` to region k (`:inner`). Shared by the layered
# inclusions whose regions are bounded by ascending radii.
_locate_region(radii::NTuple{N}, r, side::Symbol) where {N} = side === :outer ?
    something(findfirst(>(r), radii), N + 1) : something(findfirst(≥(r), radii), N + 1)

"""
    _resolve_layer(sphere, r; side, layer) -> Int

Region index to evaluate the field in.  `layer` short-circuits the lookup;
otherwise [`layer_index`](@ref) decides from `r`.

A **symbolic** radius cannot be located by comparison — `Symbolics.Num` and
`SymPyPythonCall.Sym` subtype `Real` without being ordered — so the lookup is refused
with an actionable message rather than a `MethodError` deep in a `while`.
Symbolic work is exactly the case where the region is known up front, so
passing `layer = k` costs nothing and keeps the whole reconstruction
symbolic.
"""
@inline _resolve_layer(sphere::LayeredSphere, r; side::Symbol, layer) =
    _resolve_region(sphere, layer_count(sphere), r, side, layer)

# The region named by `layer`, checked, or else located from `r` by `layer_index`.
@inline function _resolve_region(incl, N::Int, r, side::Symbol, layer::Integer)
    1 ≤ layer ≤ N + 1 ||
        throw(ArgumentError("layer must be in 1..$(N + 1) (N+1 = matrix), got $(layer)"))
    return Int(layer)
end

@inline function _resolve_region(incl, N::Int, r, side::Symbol, ::Nothing)
    is_hard_numeric(typeof(r)) || throw(
        ArgumentError(
            "cannot locate a symbolic radius by comparison; pass `layer = k` " *
                "explicitly (1..$(N) for a layer, $(N + 1) for the matrix)"
        )
    )
    return layer_index(incl, r; side)
end

"""
    _at_origin(r) -> Bool

Whether `r` is the exact origin, where the ``1/r^3`` and ``1/r^5`` mode terms are
switched off (their amplitudes vanish identically in the core).  Gated on
`TensND.is_hard_numeric` so a symbolic radius always takes the general
branch and keeps its closed form.
"""
@inline _at_origin(r) = is_hard_numeric(typeof(r)) && iszero(r)

# ── Point argument: Cartesian vector or spherical coordinates ────────────────

"""
    _radial_frame(x) -> (r, n)
    _radial_frame(r, θ, φ) -> (r, n)

Radius and unit radial direction of a point.  The Cartesian form accepts
anything `TensND.canonical_vector` understands (`Vec{3}`, `NTuple{3}`, an
`AbstractVector`, a 1st-order `AbstractTens`).  The spherical form uses the
package-wide convention `θ` = colatitude measured from ``\\underline{e}_3``, `φ` = azimuth
in the ``(\\underline{e}_1, \\underline{e}_2)`` plane.

At ``r = 0`` the direction is undefined; `(0, 0, 1)` is returned, which is
harmless because every Walpole coefficient of the field is axis-independent
there (see [`local_gradient_gradient_concentration`](@ref)).
"""
function _radial_frame(x)
    v = TensND.canonical_vector(x)
    r = sqrt(v[1]^2 + v[2]^2 + v[3]^2)
    T = typeof(r)
    _at_origin(r) && return r, (zero(T), zero(T), one(T))
    return r, (v[1] / r, v[2] / r, v[3] / r)
end

# 𝐞_r is the last of the unit vectors (𝐞_θ, 𝐞_φ, 𝐞_r) of the spherical chart of TensND.
function _radial_frame(r, θ, φ)
    E = TensND.unit_vectors(TensND.SphericalChart(), (θ, φ, r))
    return r, (E[1, 3], E[2, 3], E[3, 3])
end

# ── Cached solution: elasticity ──────────────────────────────────────────────

"""
    LayeredSphereFields(sphere, C₀)

Precomputed pointwise elastic solution of a [`LayeredSphere`](@ref)
embedded in the isotropic matrix `C₀`: the per-region amplitudes of the
spherical mode pair ``(\\tilde A, \\tilde B)`` and of the four deviatoric Love modes
``(a, b, c, d)``, for ``k = 1, \\dots, N`` the layers and ``k = N+1`` the matrix, under a
unit remote strain.

Build it once and pass it wherever `(sphere, C₀)` is accepted. Every
`local_*` entry point also takes `(sphere, C₀)` directly, but that form
re-runs the whole recurrence on every call — fine for a handful of points,
wasteful for the thousands a field map needs.

```julia
sol = LayeredSphereFields(sphere, C₀)
A   = local_gradient_gradient_concentration(sol, x)
```

See also [`LayeredSphereTransportFields`](@ref).
"""
struct LayeredSphereFields{T, N, Np1, S, C}
    sphere::S
    C₀::C
    κμ::NTuple{N, Tuple{T, T}}
    κμ₀::Tuple{T, T}
    AB::NTuple{Np1, Tuple{T, T}}
    abcd::NTuple{Np1, NTuple{4, T}}
end

function LayeredSphereFields(
        sphere::LayeredSphere{T, N}, C₀::TensND.TensISO{4, 3}
    ) where {T, N}
    κμ = _bulk_layer_moduli(sphere)
    κ₀, μ₀ = TensND.k_mu(C₀)
    TP = _bulk_promote(sphere, κμ, κ₀, μ₀)
    radii = sphere.radii

    inside, s_matrix = _bulk_state_seq(sphere, κ₀, μ₀)
    A_inf, B_inf = _bulk_extract_AB(
        TP(radii[N]), TP(κ₀), TP(μ₀), s_matrix[1], s_matrix[2]
    )
    inv_A_inf = one(TP) / A_inf

    # `B₁ = 0` exactly: the core expansion `u = A r + B/r²` must stay finite
    # at the origin.  The seed enforces it, but recovering it through
    # `_bulk_extract_AB` leaves an `O(eps)` residue that `B̃/r³` amplifies
    # without bound as `r → 0`.  Write the zero down instead.
    AB = ntuple(Val(N + 1)) do k
        if k > N
            (one(TP), B_inf * inv_A_inf)
        else
            (κk, μk) = κμ[k]
            Ak, Bk = _bulk_extract_AB(
                TP(radii[k]), TP(κk), TP(μk), inside[k][1], inside[k][2]
            )
            k == 1 ? (Ak * inv_A_inf, zero(TP)) : (Ak * inv_A_inf, Bk * inv_A_inf)
        end
    end

    abcd = _shear_amplitude_seq(sphere, C₀)

    κμ_p = ntuple(k -> (TP(κμ[k][1]), TP(κμ[k][2])), Val(N))
    return LayeredSphereFields{TP, N, N + 1, typeof(sphere), typeof(C₀)}(
        sphere, C₀, κμ_p, (TP(κ₀), TP(μ₀)), AB, abcd
    )
end

layer_count(f::LayeredSphereFields{T, N}) where {T, N} = N
layer_index(f::LayeredSphereFields, r; side::Symbol = :outer) =
    layer_index(f.sphere, r; side)

"""
    _region_moduli(f, k) -> (κ, μ)

Bulk and shear moduli of region `k` (the matrix for `k = N+1`).
"""
@inline _region_moduli(f::LayeredSphereFields{T, N}, k::Int) where {T, N} =
    k ≤ N ? f.κμ[k] : f.κμ₀

"""
    region_stiffness(f::LayeredSphereFields, k) -> TensISO{4,3}

Stiffness tensor of region `k`, the matrix `C₀` for `k = N+1`.
"""
function region_stiffness(f::LayeredSphereFields{T, N}, k::Int) where {T, N}
    κ, μ = _region_moduli(f, k)
    return TensISO{3}(3 * κ, 2 * μ)
end

# The pointwise stress is the stiffness applied to the strain, which an
# incompressible region (k = ∞, zero volumetric strain) turns into ∞·0: its
# pressure is a field of its own. Refuse rather than return NaN; the averaged
# stress (`flux_gradient_concentration`, `layer_flux_average`) is available.
function _stress_stiffness(f::LayeredSphereFields, k::Int)
    κ, _ = _region_moduli(f, k)
    _is_incompressible(κ) && throw(
        ArgumentError(
            "the pointwise stress of region $k is not available: the region is " *
                "incompressible (k = ∞), so its pressure is not a function of its " *
                "strain. Its average stress is: use `layer_flux_average` or " *
                "`flux_gradient_concentration`."
        )
    )
    return region_stiffness(f, k)
end

# ── Radial scalars ───────────────────────────────────────────────────────────

"""
    _radial_scalars(f, k, r) -> (f_over_r, fp, g_over_r, gp, h_over_r, hp)

The six radial functions the pointwise field is built from, in region `k`
at radius `r`:

- spherical: ``f/r = \\tilde A + \\tilde B/r^3`` and ``f' = \\tilde A - 2\\tilde B/r^3``;
- deviatoric: ``g/r``, ``g'``, ``h/r``, ``h'`` with
  ``g = a r + b\\gamma r^3 - c/r^4 + s\\,d/r^2`` and
  ``h = -b\\delta r^3 + \\tfrac{5}{2}\\,c/r^4 + \\eta\\,d/r^2``, where ``b`` and ``d`` are the
  amplitudes of modes 2 and 4 scaled by ``s = \\mu/(k + \\mu)`` and
  ``(\\gamma, \\delta, \\eta) = (15 - 4s, 6 + 11s, \\tfrac{3}{2} - s)`` — that is
  ``(15x+11, 6x+17, \\tfrac{3x+1}{2})\\,s`` with ``x = k/\\mu``, finite at ``k = \\infty``
  ([`_shear_mode_coefficients`](@ref)).

The four deviatoric scalars are evaluated as MODE SUMS, never as a division
of ``g(r)`` by ``r``. In the core ``c = d = 0`` exactly, so each one reduces to a
polynomial in ``r^2`` — finite and accurate all the way down to ``r = 0``, where
forming ``g(r)/r`` would divide two vanishing quantities.
"""
@inline function _radial_scalars(f::LayeredSphereFields{T}, k::Int, r) where {T}
    κ, μ = _region_moduli(f, k)
    Ã, B̃ = f.AB[k]
    a, b, c, d = f.abcd[k]
    TR = promote_type(T, typeof(r))
    rr = TR(r)

    sm, γ, δ, η = _shear_mode_coefficients(TR(κ), TR(μ))

    r² = rr * rr
    ir³ = _at_origin(rr) ? zero(TR) : one(TR) / (r² * rr)
    ir⁵ = _at_origin(rr) ? zero(TR) : ir³ / r²

    f_over_r = TR(Ã) + TR(B̃) * ir³
    fp = TR(Ã) - 2 * TR(B̃) * ir³

    bγ = TR(b) * γ
    bδ = TR(b) * δ
    cc = TR(c)
    dd = TR(d)

    g_over_r = TR(a) + bγ * r² - cc * ir⁵ + sm * dd * ir³
    gp = TR(a) + 3 * bγ * r² + 4 * cc * ir⁵ - 2 * sm * dd * ir³
    h_over_r = -bδ * r² + (5 // 2) * cc * ir⁵ + η * dd * ir³
    hp = -3 * bδ * r² - 10 * cc * ir⁵ - 2 * η * dd * ir³

    return f_over_r, fp, g_over_r, gp, h_over_r, hp
end

# ── The pointwise strain concentration tensor ─────────────────────────────────

"""
    local_gradient_gradient_concentration(f_or_sphere, [C₀,] x; side = :outer) -> TensTI{4,3}
    local_gradient_gradient_concentration(f_or_sphere, [K₀,] x; side = :outer) -> TensTI{2,3}

In elasticity, with a fourth-order matrix stiffness `C₀`:
Pointwise strain-strain concentration tensor ``\\mathbb{A}(\\underline{x})``, so that the local
strain under a remote uniform strain ``\\boldsymbol{\\varepsilon}^{\\infty}`` is ``\\boldsymbol{\\varepsilon}(\\underline{x}) = \\mathbb{A}(\\underline{x}):\\boldsymbol{\\varepsilon}^{\\infty}``. Valid at
every point: inside any layer **and** in the surrounding matrix, with
perfect or imperfect interfaces.

The point `x` is either a Cartesian vector (`Vec{3}`, `NTuple{3}`,
`AbstractVector`, 1st-order `AbstractTens`) or spherical coordinates given
as three arguments `(r, θ, φ)`, `θ` the colatitude from ``\\underline{e}_3``.

The result is transversely isotropic about ``\\underline{n} = \\underline{x}/\\lVert\\underline{x}\\rVert`` — the configuration
is rotation-invariant about the center — and has **no major symmetry**, so
it comes back as a general `TensTI{4,T,6}`, six Walpole scalars plus the
axis, in the canonical basis.

At ``\\underline{x} = \\underline{0}`` every Walpole coefficient degenerates to the isotropic pair
``(\\tilde A_1, a_1)``, so the returned tensor is the same for any axis; `(0,0,1)` is
used. Here ``a_1`` is the **pointwise** core value and differs in general
from the layer average ``\\beta_1``, which folds in the mode-2 term.

`side` disambiguates a point lying exactly on an interface — see
[`layer_index`](@ref).

See also [`local_flux_gradient_concentration`](@ref), [`local_gradient_flux_concentration`](@ref),
[`local_flux_flux_concentration`](@ref), [`local_gradient`](@ref),
[`LayeredSphereFields`](@ref).

In conduction, with a second-order matrix conductivity `K₀`:
Pointwise gradient-gradient concentration ``\\boldsymbol{A}(\\underline{x})``, so that the local
temperature gradient under a remote uniform gradient ``\\underline{\\operatorname{grad}}\\,T^{\\infty}`` is
``\\underline{\\operatorname{grad}}\\,T(\\underline{x}) = \\boldsymbol{A}(\\underline{x})\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty}``. Valid in any layer and in the matrix, with perfect,
Kapitza or surface-conductive interfaces.

``\\boldsymbol{A}(\\underline{x}) = f'(r)\\,\\underline{n}\\otimes\\underline{n} + (f(r)/r)(\\boldsymbol{1} - \\underline{n}\\otimes\\underline{n})`` is transversely isotropic about
``\\underline{n} = \\underline{x}/\\lVert\\underline{x}\\rVert`` and comes back as a `TensTI{2,T,2}`. Same argument forms and same `side` convention as in elasticity.
"""
function local_gradient_gradient_concentration end

function local_gradient_gradient_concentration(
        f::LayeredSphereFields, x; side::Symbol = :outer, layer = nothing
    )
    r, n = _radial_frame(x)
    return _local_A(f, r, n, _resolve_layer(f.sphere, r; side, layer))
end

function local_gradient_gradient_concentration(
        f::LayeredSphereFields, r, θ, φ; side::Symbol = :outer, layer = nothing
    )
    rr, n = _radial_frame(r, θ, φ)
    return _local_A(f, rr, n, _resolve_layer(f.sphere, rr; side, layer))
end

function _local_A(f::LayeredSphereFields{T}, r, n, k::Int) where {T}
    f_over_r, fp, g_over_r, gp, h_over_r, hp = _radial_scalars(f, k, r)

    G₂ = gp - g_over_r + 2 * h_over_r
    G₃ = hp - 3 * h_over_r
    G₄ = h_over_r

    TR = typeof(g_over_r)
    sq2 = sqrt(TR(2))
    z = zero(TR)

    P = fp / 3
    Q = f_over_r / 3
    A_bulk = TensND.TensTI{4}(P, 2 * Q, sq2 * P, sq2 * Q, z, z, n)

    A_dev = TensND.TensTI{4}(
        g_over_r + G₂ + G₃ + G₄,
        g_over_r,
        z,
        sq2 * G₄,
        g_over_r,
        g_over_r + G₂ / 2,
        n,
    )

    𝕂 = TensISO{3}(z, one(TR))
    return A_bulk + A_dev ⊡ 𝕂
end

"""
    local_flux_gradient_concentration(f_or_sphere, [C₀,] x; side = :outer) -> TensTI{4,3}
    local_flux_gradient_concentration(f_or_sphere, [K₀,] x; side = :outer) -> TensTI{2,3}

In elasticity, with a fourth-order matrix stiffness `C₀`:
Pointwise stress-strain concentration ``\\mathbb{C}(\\underline{x}):\\mathbb{A}(\\underline{x})``: the local stress under
a remote uniform **strain** ``\\boldsymbol{\\varepsilon}^{\\infty}`` is `σ(x) = local_flux_gradient_concentration(…) ⊡ ε∞`.
``\\mathbb{C}(\\underline{x})`` is the stiffness of the region containing `x` (the matrix outside).

Twin of [`local_gradient_gradient_concentration`](@ref); same arguments and conventions.

In conduction, with a second-order matrix conductivity `K₀`:
Pointwise flux-gradient concentration ``-k(\\underline{x})\\,\\boldsymbol{A}(\\underline{x})``: the local flux under a
remote uniform gradient ``\\underline{\\operatorname{grad}}\\,T^{\\infty}`` is `q(x) = local_flux_gradient_concentration(…) · ∇T∞`,
with the Fourier / Fick sign convention ``\\underline{q} = -k\\,\\underline{\\operatorname{grad}}\\,T``.
"""
function local_flux_gradient_concentration end

"""
    local_gradient_flux_concentration(f_or_sphere, [C₀,] x; side = :outer) -> TensTI{4,3}
    local_gradient_flux_concentration(f_or_sphere, [K₀,] x; side = :outer) -> TensTI{2,3}

In elasticity, with a fourth-order matrix stiffness `C₀`:
Pointwise strain-stress concentration ``\\mathbb{A}(\\underline{x}):\\mathbb{S}_0``, ``\\mathbb{S}_0 = \\mathbb{C}_0^{-1}``: the local
strain under a remote uniform **stress** ``\\boldsymbol{\\sigma}^{\\infty}`` is
`ε(x) = local_gradient_flux_concentration(…) ⊡ σ∞`.

Exact because the remote medium is uniform: ``\\boldsymbol{\\varepsilon}^{\\infty} = \\mathbb{S}_0:\\boldsymbol{\\sigma}^{\\infty}``.
Twin of [`local_gradient_gradient_concentration`](@ref); same arguments and conventions.

In conduction, with a second-order matrix conductivity `K₀`:
Pointwise gradient-flux concentration ``-\\boldsymbol{A}(\\underline{x})\\cdot\\boldsymbol{K}_0^{-1}`` (the remote
gradient of a remote flux is ``\\underline{\\operatorname{grad}}\\,T^{\\infty} = -\\boldsymbol{K}_0^{-1}\\cdot\\underline{q}^{\\infty}``): the local gradient
under a remote uniform **flux** ``\\underline{q}^{\\infty}`` is `∇T(x) = local_gradient_flux_concentration(…) · q∞`.
"""
function local_gradient_flux_concentration end

"""
    local_flux_flux_concentration(f_or_sphere, [C₀,] x; side = :outer) -> TensTI{4,3}
    local_flux_flux_concentration(f_or_sphere, [K₀,] x; side = :outer) -> TensTI{2,3}

In elasticity, with a fourth-order matrix stiffness `C₀`:
Pointwise stress-stress concentration ``\\mathbb{C}(\\underline{x}):\\mathbb{A}(\\underline{x}):\\mathbb{S}_0``: the local stress
under a remote uniform **stress** ``\\boldsymbol{\\sigma}^{\\infty}`` is
`σ(x) = local_flux_flux_concentration(…) ⊡ σ∞`.

Twin of [`local_gradient_gradient_concentration`](@ref); same arguments and conventions.

In conduction, with a second-order matrix conductivity `K₀`:
Pointwise flux-flux concentration ``k(\\underline{x})\\,\\boldsymbol{A}(\\underline{x})\\cdot\\boldsymbol{K}_0^{-1}``, the identity in
a homogeneous medium: the local flux under
a remote uniform **flux** ``\\underline{q}^{\\infty}`` is `q(x) = local_flux_flux_concentration(…) · q∞`.
"""
function local_flux_flux_concentration end

for (name, pre, post) in (
        (:local_flux_gradient_concentration, true, false),
        (:local_gradient_flux_concentration, false, true),
        (:local_flux_flux_concentration, true, true),
    )
    @eval function $name(
            f::LayeredSphereFields, x; side::Symbol = :outer, layer = nothing
        )
        r, n = _radial_frame(x)
        k = _resolve_layer(f.sphere, r; side, layer)
        return _local_A_scaled(f, r, n, k, Val($pre), Val($post))
    end
    @eval function $name(
            f::LayeredSphereFields, r, θ, φ; side::Symbol = :outer, layer = nothing
        )
        rr, n = _radial_frame(r, θ, φ)
        k = _resolve_layer(f.sphere, rr; side, layer)
        return _local_A_scaled(f, rr, n, k, Val($pre), Val($post))
    end
end

function _local_A_scaled(
        f::LayeredSphereFields, r, n, k::Int, ::Val{pre}, ::Val{post}
    ) where {pre, post}
    A = _local_A(f, r, n, k)
    if pre
        A = _stress_stiffness(f, k) ⊡ A
    end
    if post
        A = A ⊡ inv(f.C₀)
    end
    return A
end

# ── Field evaluators ─────────────────────────────────────────────────────────

"""
    local_gradient(f_or_sphere, [C₀,] x, ε∞; side = :outer) -> Tens{2,3}
    local_gradient(f_or_sphere, [K₀,] x, ∇T∞; side = :outer) -> Tens{1,3}

In elasticity, with a fourth-order matrix stiffness `C₀`:
Local strain tensor at `x` under the remote uniform strain `ε∞`, i.e.
`local_gradient_gradient_concentration(…) ⊡ ε∞`. `x` is Cartesian, or replace it by three
arguments `(r, θ, φ)`.

In conduction, with a second-order matrix conductivity `K₀`:
Local temperature gradient at `x` under the remote uniform gradient `∇T∞`,
i.e. `local_gradient_gradient_concentration(…) · ∇T∞`. The result is an order-1
tensor in the canonical basis; `components(g)` gives its `Vec`.
"""
function local_gradient end

"""
    local_flux(f_or_sphere, [C₀,] x, ε∞; side = :outer) -> Tens{2,3}
    local_flux(f_or_sphere, [K₀,] x, ∇T∞; side = :outer) -> Tens{1,3}

In elasticity, with a fourth-order matrix stiffness `C₀`:
Local stress tensor at `x` under the remote uniform strain `ε∞`, i.e.
``\\mathbb{C}(\\underline{x}):\\boldsymbol{\\varepsilon}(\\underline{x})``, ``\\boldsymbol{\\varepsilon}(\\underline{x})`` being `local_gradient(…)` and ``\\mathbb{C}(\\underline{x})`` the stiffness of the region containing
the point (the matrix `C₀` outside the composite sphere).

In conduction, with a second-order matrix conductivity `K₀`:
Local flux at `x` under the remote uniform gradient `∇T∞`, with the
Fourier / Fick convention ``\\underline{q} = -k(\\underline{x})\\,\\underline{\\operatorname{grad}}\\,T(\\underline{x})``, ``k(\\underline{x})`` the conductivity of the
region containing the point (the matrix outside). The result is an order-1 tensor in the
canonical basis; `components(q)` gives its `Vec`.
"""
function local_flux end

"""
    local_displacement(f_or_sphere, [C₀,] x, ε∞; side = :outer) -> Tens{1,3}

Local displacement at `x` under the remote uniform strain `ε∞`, an order-1 tensor in the
canonical basis (`components(u)` gives its `Vec`):

```math
\\underline{u} = \\frac{\\mathrm{tr}\\,\\boldsymbol{\\varepsilon}^{\\infty}}{3}\\,f(r)\\,\\underline{n}
  + g(r)\\,(\\boldsymbol{\\varepsilon}^{\\infty\\mathrm{d}}\\cdot\\underline{n})
  + h(r)\\,(\\underline{n}\\cdot\\boldsymbol{\\varepsilon}^{\\infty\\mathrm{d}}\\cdot\\underline{n})\\,\\underline{n}
```

with ``f = \\tilde A r + \\tilde B/r^2``, ``\\boldsymbol{\\varepsilon}^{\\infty\\mathrm{d}}`` the deviatoric part of ``\\boldsymbol{\\varepsilon}^{\\infty}`` and ``g``, ``h`` the deviatoric radial functions of the
four Love modes. The rigid-body translation is fixed by ``\\underline{u} \\to \\boldsymbol{\\varepsilon}^{\\infty}\\cdot\\underline{x}`` at
infinity, and ``\\underline{u}(\\underline{0}) = \\underline{0}``.

Across a [`SpringInterface`](@ref) the displacement is discontinuous; use
`side` to select the limit (see [`layer_index`](@ref)).
"""
function local_displacement end

function local_gradient(
        f::LayeredSphereFields, x, ε∞; side::Symbol = :outer, layer = nothing
    )
    r, n = _radial_frame(x)
    return _local_A(f, r, n, _resolve_layer(f.sphere, r; side, layer)) ⊡ ε∞
end

function local_gradient(
        f::LayeredSphereFields, r, θ, φ, ε∞; side::Symbol = :outer, layer = nothing
    )
    rr, n = _radial_frame(r, θ, φ)
    return _local_A(f, rr, n, _resolve_layer(f.sphere, rr; side, layer)) ⊡ ε∞
end

function local_flux(
        f::LayeredSphereFields, x, ε∞; side::Symbol = :outer, layer = nothing
    )
    r, n = _radial_frame(x)
    k = _resolve_layer(f.sphere, r; side, layer)
    return _stress_stiffness(f, k) ⊡ (_local_A(f, r, n, k) ⊡ ε∞)
end

function local_flux(
        f::LayeredSphereFields, r, θ, φ, ε∞; side::Symbol = :outer, layer = nothing
    )
    rr, n = _radial_frame(r, θ, φ)
    k = _resolve_layer(f.sphere, rr; side, layer)
    return _stress_stiffness(f, k) ⊡ (_local_A(f, rr, n, k) ⊡ ε∞)
end

function _local_u(f::LayeredSphereFields, r, n, k::Int, ε∞)
    f_over_r, _, g_over_r, _, h_over_r, _ = _radial_scalars(f, k, r)

    # Canonical components: `n` is canonical, and `ε∞[i, j]` reads a strain
    # written in a rotated basis in that basis (free when it is canonical).
    E = TensND.canonical_components(ε∞)
    e_v = (E[1, 1] + E[2, 2] + E[3, 3]) / 3
    # Deviatoric part of the remote strain, applied to n.
    En = ntuple(i -> sum(E[i, j] * n[j] for j in 1:3) - e_v * n[i], 3)
    s = sum(En[i] * n[i] for i in 1:3)

    fr = f_over_r * r
    gr = g_over_r * r
    hr = h_over_r * r
    return MFH_Core._vector_field(
        ntuple(i -> e_v * fr * n[i] + gr * En[i] + hr * s * n[i], 3)
    )
end

function local_displacement(
        f::LayeredSphereFields, x, ε∞; side::Symbol = :outer, layer = nothing
    )
    r, n = _radial_frame(x)
    return _local_u(f, r, n, _resolve_layer(f.sphere, r; side, layer), ε∞)
end

function local_displacement(
        f::LayeredSphereFields, r, θ, φ, ε∞; side::Symbol = :outer, layer = nothing
    )
    rr, n = _radial_frame(r, θ, φ)
    return _local_u(f, rr, n, _resolve_layer(f.sphere, rr; side, layer), ε∞)
end

# ── Bridge back to the layer averages ────────────────────────────────────────

"""
    shell_concentration(f::LayeredSphereFields, k) -> (α_k, β_k)

Volume-averaged bulk and shear concentration of layer `k`, recovered from
the cached pointwise amplitudes: ``\\alpha_k = \\tilde A_k`` (the spherical concentration is
uniform inside a layer) and
``\\beta_k = a_k + b_k\\,F_k``, with ``F_k`` = `_layer_avg_dev_shear_factor(r_{k-1}, r_k, κ_k, μ_k)`.

Identical by construction to `_bulk_concentration` and `_shear_concentration`,
which is the point: the pointwise reconstruction and the averaged path
share their amplitudes and cannot drift apart.
"""
function shell_concentration(f::LayeredSphereFields{T, N}, k::Int) where {T, N}
    1 ≤ k ≤ N || throw(BoundsError(f.sphere, k))
    radii = f.sphere.radii
    κk, μk = f.κμ[k]
    a, b, _, _ = f.abcd[k]
    r_a = k == 1 ? zero(T) : radii[k - 1]
    return f.AB[k][1], a + b * _layer_avg_dev_shear_factor(r_a, radii[k], κk, μk)
end

# ── Cached solution: transport ───────────────────────────────────────────────

"""
    LayeredSphereTransportFields(sphere, K₀)

Precomputed pointwise transport (thermal / electric / Darcy) solution of a
[`LayeredSphere`](@ref) in the isotropic matrix `K₀`: the per-region
amplitudes ``(\\tilde A, \\tilde B)`` of ``T = (\\tilde A r + \\tilde B/r^2)\\,(\\underline{n}\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty})``, for ``k = 1, \\dots, N`` the layers
and ``k = N+1`` the matrix, under a unit remote gradient.

Transport twin of [`LayeredSphereFields`](@ref).
"""
struct LayeredSphereTransportFields{T, N, Np1, S, K}
    sphere::S
    K₀::K
    k_layers::NTuple{N, T}
    k₀::T
    AB::NTuple{Np1, Tuple{T, T}}
end

function LayeredSphereTransportFields(
        sphere::LayeredSphere{T, N}, K₀::TensND.TensISO{2, 3}
    ) where {T, N}
    k_layers = _cond_layer_moduli(sphere)
    k₀ = _iso_scalar(K₀)
    TP = promote_type(
        T, typeof(k₀), ntuple(k -> typeof(k_layers[k]), N)...,
        interfaces_eltype(sphere.interfaces)
    )
    radii = sphere.radii

    inside, s_matrix = _cond_state_seq(sphere, k₀)
    A_inf, B_inf = _cond_extract_AB(TP(radii[N]), TP(k₀), s_matrix[1], s_matrix[2])
    inv_A_inf = one(TP) / A_inf

    # `B₁ = 0` exactly — same regularity argument as in the elastic case.
    AB = ntuple(Val(N + 1)) do k
        if k > N
            (one(TP), B_inf * inv_A_inf)
        else
            Ak, Bk = _cond_layer_AB(radii, k_layers, k, inside[k][1], inside[k][2])
            k == 1 ? (Ak * inv_A_inf, zero(TP)) : (Ak * inv_A_inf, Bk * inv_A_inf)
        end
    end

    return LayeredSphereTransportFields{TP, N, N + 1, typeof(sphere), typeof(K₀)}(
        sphere, K₀, ntuple(k -> TP(k_layers[k]), Val(N)), TP(k₀), AB
    )
end

layer_count(f::LayeredSphereTransportFields{T, N}) where {T, N} = N
layer_index(f::LayeredSphereTransportFields, r; side::Symbol = :outer) =
    layer_index(f.sphere, r; side)

@inline _region_conductivity(f::LayeredSphereTransportFields{T, N}, k::Int) where {T, N} =
    k ≤ N ? f.k_layers[k] : f.k₀

@inline function _cond_radial_scalars(f::LayeredSphereTransportFields{T}, k::Int, r) where {T}
    Ã, B̃ = f.AB[k]
    TR = promote_type(T, typeof(r))
    rr = TR(r)
    ir³ = _at_origin(rr) ? zero(TR) : one(TR) / (rr * rr * rr)
    return TR(Ã) + TR(B̃) * ir³, TR(Ã) - 2 * TR(B̃) * ir³   # (f/r, f′)
end


function _local_K(f::LayeredSphereTransportFields, r, n, k::Int)
    f_over_r, fp = _cond_radial_scalars(f, k, r)
    return TensND.TensTI{2}(f_over_r, fp, n)     # (transverse, axial)
end

for (name, pre, post) in (
        (:local_gradient_gradient_concentration, false, false),
        (:local_flux_gradient_concentration, true, false),
        (:local_gradient_flux_concentration, false, true),
        (:local_flux_flux_concentration, true, true),
    )
    @eval function $name(
            f::LayeredSphereTransportFields, x; side::Symbol = :outer, layer = nothing
        )
        r, n = _radial_frame(x)
        k = _resolve_layer(f.sphere, r; side, layer)
        return _local_K_scaled(f, r, n, k, Val($pre), Val($post))
    end
    @eval function $name(
            f::LayeredSphereTransportFields, r, θ, φ; side::Symbol = :outer, layer = nothing
        )
        rr, n = _radial_frame(r, θ, φ)
        k = _resolve_layer(f.sphere, rr; side, layer)
        return _local_K_scaled(f, rr, n, k, Val($pre), Val($post))
    end
end

function _local_K_scaled(
        f::LayeredSphereTransportFields, r, n, k::Int, ::Val{pre}, ::Val{post}
    ) where {pre, post}
    A = _local_K(f, r, n, k)
    if pre
        A = -_region_conductivity(f, k) * A
    end
    if post
        # the remote gradient of a remote flux: ∇T∞ = −K₀⁻¹ · q∞
        A = -A ⋅ inv(f.K₀)
    end
    return A
end

"""
    local_temperature(f_or_sphere, [K₀,] x, ∇T∞; side = :outer) -> Number

Local temperature (or pressure / potential) at `x` under the remote uniform
gradient `∇T∞`: ``T = f(r)\\,(\\underline{n}\\cdot\\underline{\\operatorname{grad}}\\,T^{\\infty})``, normalized so that ``T \\to \\underline{\\operatorname{grad}}\\,T^{\\infty}\\cdot\\underline{x}`` at
infinity and ``T(\\underline{0}) = 0``.

Discontinuous across a [`KapitzaInterface`](@ref); use `side` to pick the
limit (see [`layer_index`](@ref)).
"""
function local_temperature end


function _local_T(f::LayeredSphereTransportFields, r, n, k::Int, ∇T∞)
    f_over_r, _ = _cond_radial_scalars(f, k, r)
    g = TensND.canonical_vector(∇T∞)
    return f_over_r * r * sum(n[i] * g[i] for i in 1:3)
end

function local_temperature(
        f::LayeredSphereTransportFields, x, ∇T∞; side::Symbol = :outer, layer = nothing
    )
    r, n = _radial_frame(x)
    return _local_T(f, r, n, _resolve_layer(f.sphere, r; side, layer), ∇T∞)
end

function local_temperature(
        f::LayeredSphereTransportFields, r, θ, φ, ∇T∞;
        side::Symbol = :outer, layer = nothing,
    )
    rr, n = _radial_frame(r, θ, φ)
    return _local_T(f, rr, n, _resolve_layer(f.sphere, rr; side, layer), ∇T∞)
end

# `𝐀 · G` with `𝐀 = (f/r)(𝟏 − n⊗n) + f′ n⊗n`, TensND's closed form of a
# transversely isotropic second-order tensor against a vector.
@inline _ti2_dot(f_over_r, fp, n, g) = TensND.TensTI{2}(f_over_r, fp, Tuple(n)) ⋅ TensND.Vec{3}(Tuple(g))

function _local_gradient_vec(f::LayeredSphereTransportFields, r, n, k::Int, ∇T∞)
    f_over_r, fp = _cond_radial_scalars(f, k, r)
    return _ti2_dot(f_over_r, fp, n, TensND.canonical_vector(∇T∞))
end

function local_gradient(
        f::LayeredSphereTransportFields, x, ∇T∞; side::Symbol = :outer, layer = nothing
    )
    r, n = _radial_frame(x)
    return MFH_Core._vector_field(_local_gradient_vec(f, r, n, _resolve_layer(f.sphere, r; side, layer), ∇T∞))
end

function local_gradient(
        f::LayeredSphereTransportFields, r, θ, φ, ∇T∞;
        side::Symbol = :outer, layer = nothing,
    )
    rr, n = _radial_frame(r, θ, φ)
    return MFH_Core._vector_field(_local_gradient_vec(f, rr, n, _resolve_layer(f.sphere, rr; side, layer), ∇T∞))
end

function local_flux(
        f::LayeredSphereTransportFields, x, ∇T∞; side::Symbol = :outer, layer = nothing
    )
    r, n = _radial_frame(x)
    k = _resolve_layer(f.sphere, r; side, layer)
    return MFH_Core._vector_field(-_region_conductivity(f, k) * _local_gradient_vec(f, r, n, k, ∇T∞))
end

function local_flux(
        f::LayeredSphereTransportFields, r, θ, φ, ∇T∞;
        side::Symbol = :outer, layer = nothing,
    )
    rr, n = _radial_frame(r, θ, φ)
    k = _resolve_layer(f.sphere, rr; side, layer)
    return MFH_Core._vector_field(-_region_conductivity(f, k) * _local_gradient_vec(f, rr, n, k, ∇T∞))
end

# ── Convenience methods taking `(sphere, C₀)` / `(sphere, K₀)` directly ──────
#
# Each rebuilds the recurrence, so they are meant for one-off evaluations.
# Anything sweeping many points should build the cached solution once.

for name in (
        :local_gradient_gradient_concentration, :local_flux_gradient_concentration,
        :local_gradient_flux_concentration, :local_flux_flux_concentration,
    )
    @eval $name(sphere::LayeredSphere, C₀::TensND.TensISO{4, 3}, args...; kw...) =
        $name(LayeredSphereFields(sphere, C₀), args...; kw...)
end

for name in (:local_gradient, :local_flux, :local_displacement)
    @eval $name(sphere::LayeredSphere, C₀::TensND.TensISO{4, 3}, args...; kw...) =
        $name(LayeredSphereFields(sphere, C₀), args...; kw...)
end

for name in (
        :local_gradient_gradient_concentration, :local_flux_gradient_concentration,
        :local_gradient_flux_concentration, :local_flux_flux_concentration,
        :local_temperature, :local_gradient, :local_flux,
    )
    @eval $name(sphere::LayeredSphere, K₀::TensND.TensISO{2, 3}, args...; kw...) =
        $name(LayeredSphereTransportFields(sphere, K₀), args...; kw...)
end
