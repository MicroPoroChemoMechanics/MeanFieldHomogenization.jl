# =============================================================================
#  lattice_sums.jl — interaction with all the periodic images of a source
#  inclusion, truncated to a cluster of finite radius.
#
#      𝕋̄^{ab} = Σ_{n ∈ Z^d, ‖r_ab + nL‖ ≤ R_c}  𝕋^{ab}(r_ab + nL)
#
#  Convergence.  The sum is only conditionally convergent if taken over all of
#  Z^d, and the summation order then has to be prescribed — this is the
#  difficulty Brisard et al. (2023) discuss around their Eq. (28), where they
#  have to add a heuristic correction to a naive real-space lattice sum.
#
#  The *cluster* truncation used here does not have that problem, and Molinari
#  & El Mouden (1996) prove why in their Appendix B: the interaction kernel
#  integrates to zero over the exterior of any sphere centered on the receiver,
#
#       ∫_{‖x-x_a‖ > R_c} 𝔾⁰(x - x_a) dV = 0 ,
#
#  so the contribution of the images beyond a *spherical* cutoff tends to zero
#  as R_c grows.  Summing over a sphere of images — not over a cube — is
#  therefore not a detail but the reason the truncation is legitimate, and it
#  is why `periodic_images` enumerates a ball rather than a box.
# =============================================================================

"""
    periodic_images(r, L, R_c; skip_self=false) -> Vector

Translations ``\\underline{r} + L\\,\\underline{n}``, ``\\underline{n} \\in \\mathbb{Z}^d``, whose norm is at most ``R_c``, for a cubic
period ``L``. The null vector is never among them: it arises for ``\\underline{r} = \\underline{0}``
alone, where the source is the receiver itself, whose self term is not an image
([`self_interaction_tensor`](@ref)). `skip_self` is accepted and changes nothing.

Enumerating a ball rather than a box is what makes the truncated lattice sum
converge — see the file header and
[molinari1996](@cite), App. B.
"""
periodic_images(r::AbstractVector, L::Real, R_c::Real; skip_self::Bool = false) =
    _periodic_images(Val(length(r)), r, L, R_c)

# The dimension as a type: the images are static vectors of that length, in the
# element type of the separation and of the period.
function _periodic_images(::Val{d}, r::AbstractVector, L::Real, R_c::Real) where {d}
    T = float(promote_type(eltype(r), typeof(L)))
    nmax = ceil(Int, (R_c + sqrt(sum(abs2, r))) / L) + 1
    out = SVector{d, T}[]
    for n in Iterators.product(ntuple(_ -> (-nmax):nmax, Val(d))...)
        x = SVector{d, T}(ntuple(i -> r[i] + n[i] * L, Val(d)))
        nrm² = sum(abs2, x)
        iszero(nrm²) && continue
        nrm² ≤ R_c^2 && push!(out, x)
    end
    return out
end

"""
    lattice_interaction_tensor(incl_a, incl_b, r, P₀, L, R_c; kw...) -> AbstractTens

Sum of [`interaction_tensor`](@ref) over every periodic image of the source
inclusion lying within the cluster radius `R_c` of the receiver, for a cubic
cell of side `L`:

```math
\\bar{\\mathbb{T}}^{ab} = \\sum_{\\|\\underline{r}_{ab} + L\\,\\underline{n}\\| \\le R_c}
   \\mathbb{T}^{ab}(\\underline{r}_{ab} + L\\,\\underline{n}) ,
\\qquad \\underline{n} \\in \\mathbb{Z}^d .
```

When `incl_a` and `incl_b` are the *same* inclusion of the cell (``\\underline{r} = \\underline{0}``), the
null translation is skipped: the self term is not part of this sum, it is
[`self_interaction_tensor`](@ref).

Returns `zero` of the appropriate order when no image falls inside the cutoff,
which is the physically correct answer (a cluster reduced to the receiver
alone) and is what makes the cluster model degenerate exactly onto
Mori-Tanaka.
"""
function lattice_interaction_tensor(
        incl_a, incl_b, r::AbstractVector, P₀::TensND.AbstractTens,
        L::Real, R_c::Real; kw...
    )
    return _lattice_interaction_tensor(incl_a, incl_b, periodic_images(r, L, R_c), P₀; kw...)
end

# Function barrier: the length of `r`, hence the type of the images, is known at
# run time only.
function _lattice_interaction_tensor(incl_a, incl_b, imgs::Vector{<:SVector}, P₀::TensND.AbstractTens; kw...)
    isempty(imgs) && return zero(TensND.generic_tens(P₀))
    acc = interaction_tensor(incl_a, incl_b, imgs[1], P₀; kw...)
    for k in 2:length(imgs)
        acc = acc + interaction_tensor(incl_a, incl_b, imgs[k], P₀; kw...)
    end
    return acc
end

# A zero of the same tensor order as the reference property, generic
# (`TensND.generic_tens`) rather than `zero(::TensTI)`, which would narrow the
# symmetry class (`zero(TensTI)` is a `TensISO`) and produce a value that no
# longer accepts a TI update.
