# =============================================================================
#  alv_symmetrize.jl: projection of a discrete operator on an orientation distribution.
#
#  The isotropic and transversely isotropic projections of a block matrix,
#  block by block, for the order-4 (6 × 6 blocks) and order-2 (3 × 3 blocks)
#  operators, and `_maybe_symmetrize_alv`, which applies the `Symmetrize`
#  option of a phase.
# =============================================================================

# ── Iso projection of a 6n×6n block matrix (ECHOES `symmetrize=[ISO]`) ─────
#
# ECHOES applies an orientation-averaging projection to each phase
# 4-tensor whose RVE definition carries `symmetrize=[ISO]`.  For each
# 6×6 Mandel block, the iso projection is :
#   α = (1/3) Σᵢⱼ T_iijj  =  (M[1,1] + M[2,2] + M[3,3] + 2(M[1,2] + M[1,3] + M[2,3])) / 3
#   β = (Σᵢⱼ T_ijij - α) / 5  =  (trace(M) - α) / 5
#   M_iso = α 𝕁 + β 𝕂  (rebuilt via `iso_blocks_from_params` on a 1×1
#                       parameter pair).
#
# We apply this block-by-block to the (6n)×(6n) `Ñ` (and `Ã`) of the
# inclusions when their phase's `phase_symmetrize` is `IsoSymmetrize`.
# Iso averaging of a TI block over a uniform orientation distribution
# matches ECHOES `symmetrize=[ISO]` exactly.

"""
    _iso_project_blocks(M::AbstractMatrix) -> Matrix

Project every ``6\\times 6`` Mandel block of a ``6n\\times 6n`` ALV matrix to its iso
component (Reynolds average over the orthogonal group), returning a
new ``6n\\times 6n`` block matrix whose every block is iso.  Equivalent to
the ECHOES `symmetrize=[ISO]` orientation-averaging projection
applied to each ``(t_i, t_j)`` block independently.
"""
function _iso_project_blocks(M::AbstractMatrix)
    sz = size(M, 1)
    sz == size(M, 2) ||
        throw(ArgumentError("_iso_project_blocks: matrix must be square"))
    sz % 6 == 0 ||
        throw(ArgumentError("_iso_project_blocks: size $(sz) not divisible by 6"))
    n = sz ÷ 6
    T = eltype(M)
    α = zeros(T, n, n)
    β = zeros(T, n, n)
    @inbounds for i in 1:n, j in 1:n
        rows = (6 * (i - 1) + 1):(6 * i)
        cols = (6 * (j - 1) + 1):(6 * j)
        a, b = TensND.iso_average_mandel(view(M, rows, cols))
        α[i, j] = a
        β[i, j] = b
    end
    return iso_blocks_from_params(α, β)
end

"""
    _ti_project_blocks(M::AbstractMatrix, axis) -> Matrix

Exact azimuthal average about `axis` of every ``6\\times 6`` Mandel block of a
``6n\\times 6n`` ALV matrix (echoes `visco_transverse_isotropify` counterpart).
Each block is averaged independently with
[`Core.ti_average_mandel`](@ref); the non-major-symmetric content of the
blocks (``\\ell_3 \\ne \\ell_4``, antisymmetric couplings) is preserved, which the
6-parameter TI closure of `conversions.jl` cannot represent — hence the
full-matrix return.
"""
function _ti_project_blocks(M::AbstractMatrix, axis)
    sz = size(M, 1)
    sz == size(M, 2) ||
        throw(ArgumentError("_ti_project_blocks: matrix must be square"))
    sz % 6 == 0 ||
        throw(ArgumentError("_ti_project_blocks: size $(sz) not divisible by 6"))
    n = sz ÷ 6
    out = similar(M, float(eltype(M)))
    @inbounds for i in 1:n, j in 1:n
        rows = (6 * (i - 1) + 1):(6 * i)
        cols = (6 * (j - 1) + 1):(6 * j)
        out[rows, cols] = MFH_Core.ti_average_mandel(view(M, rows, cols), axis)
    end
    return out
end

"""
    _maybe_symmetrize_alv(M, sym) -> Matrix

Apply the orientation-averaging projection corresponding to `sym` to a
``6n\\times 6n`` ALV block matrix : `NoSymmetrize` (passthrough),
`IsoSymmetrize` (block-by-block exact ``\\mathrm{SO}(3)`` average) and
`TISymmetrize(axis)` (block-by-block exact azimuthal average about the
axis).
"""
@inline _maybe_symmetrize_alv(M::AbstractMatrix, ::NoSymmetrize) = M
# An operator stored by blocks: the isotropic average read on its blocks; the
# transversely isotropic one on its full matrix, and kept full.
_maybe_symmetrize_alv(R::VolterraOperator{<:TensISO{4}}, ::IsoSymmetrize) = R
_maybe_symmetrize_alv(R::VolterraOperator, ::IsoSymmetrize) = _iso_part(R)
_maybe_symmetrize_alv(R::VolterraOperator, s::TISymmetrize) = VolterraOperator(_maybe_symmetrize_alv(Matrix(R), s), R.grid)
# In the plane the rotations are those about its normal, whose average is the
# isotropic one (as in elasticity, `_apply_symmetrize`).
_maybe_symmetrize_alv(R::VolterraOperator{<:_PlaneClass}, ::TISymmetrize) = _plane_ti_error()
_plane_ti_error() = throw(
    ArgumentError(
        "`TISymmetrize` averages about an axis of space; in a two-dimensional cell the " *
            "orientations of the plane are averaged with `IsoSymmetrize()`"
    )
)
@inline _maybe_symmetrize_alv(M::AbstractMatrix, ::IsoSymmetrize) =
    _iso_project_blocks(M)
@inline _maybe_symmetrize_alv(M::AbstractMatrix, sym::TISymmetrize) =
    _ti_project_blocks(M, sym.axis)

# ── Order-2 counterparts (3 × 3 time blocks) ───────────────────────────────
#
# The projectors above slice 6 × 6 MANDEL blocks, so they apply to the
# order-4 `(6n × 6n)` ALV matrices only.  The order-2 (conduction /
# diffusion) pipeline carries `(3n × 3n)` matrices whose blocks are plain
# 2-tensors, and feeding those to `_iso_project_blocks` either throws
# ("size not divisible by 6", odd `n`) or — worse, for even `n` — silently
# reinterprets two consecutive TIME blocks as one Mandel block and returns
# a matrix that is not an orientation average of anything.

"""
    _iso_project_blocks3(M::AbstractMatrix) -> Matrix

Exact ``\\mathrm{SO}(3)`` orientation average of every ``3\\times 3`` block of a ``3n\\times 3n``
order-2 ALV matrix.  The isotropic part of a 2-tensor ``\\boldsymbol{B}`` is
``\\tfrac{1}{3}(\\mathrm{tr}\\,\\boldsymbol{B})\\,\\boldsymbol{1}``, so each block collapses onto its spherical part.
"""
function _iso_project_blocks3(M::AbstractMatrix)
    sz = size(M, 1)
    sz == size(M, 2) ||
        throw(ArgumentError("_iso_project_blocks3: matrix must be square"))
    sz % 3 == 0 ||
        throw(ArgumentError("_iso_project_blocks3: size $(sz) not divisible by 3"))
    n = sz ÷ 3
    out = zeros(float(eltype(M)), sz, sz)
    @inbounds for i in 1:n, j in 1:n
        r = 3 * (i - 1)
        c = 3 * (j - 1)
        a = (M[r + 1, c + 1] + M[r + 2, c + 2] + M[r + 3, c + 3]) / 3
        for k in 1:3
            out[r + k, c + k] = a
        end
    end
    return out
end

"""
    _ti_project_blocks3(M::AbstractMatrix, axis) -> Matrix

Exact azimuthal average about `axis` of every ``3\\times 3`` block of a
``3n\\times 3n`` order-2 ALV matrix.  Averaging a 2-tensor ``\\boldsymbol{B}`` over the
rotations about the unit vector ``\\underline{n}`` keeps three invariants — the axial
component ``a_n = \\underline{n}\\cdot\\boldsymbol{B}\\cdot\\underline{n}``, the transverse mean
``a_t = (\\mathrm{tr}\\,\\boldsymbol{B} - a_n)/2``, and the axial antisymmetric part (the
component of ``\\boldsymbol{B}`` along ``[\\underline{n}]_{\\times}``, which commutes with those rotations) —
and averages everything else to zero:

```math
\\langle\\boldsymbol{B}\\rangle = a_t\\,(\\boldsymbol{1} - \\underline{n}\\otimes\\underline{n})
  + a_n\\,\\underline{n}\\otimes\\underline{n} + c\\,[\\underline{n}]_{\\times},
\\qquad
c = \\tfrac{1}{2}\\,\\boldsymbol{B}^{\\mathrm{skew}} : [\\underline{n}]_{\\times} .
```

The antisymmetric term is preserved rather than dropped, mirroring
[`_ti_project_blocks`](@ref), which likewise keeps the block content a
symmetric closure cannot represent.
"""
function _ti_project_blocks3(M::AbstractMatrix, axis)
    sz = size(M, 1)
    sz == size(M, 2) ||
        throw(ArgumentError("_ti_project_blocks3: matrix must be square"))
    sz % 3 == 0 ||
        throw(ArgumentError("_ti_project_blocks3: size $(sz) not divisible by 3"))
    n = sz ÷ 3
    nv = _alv_unit_axis3(axis)
    out = zeros(float(eltype(M)), sz, sz)
    for i in 1:n, j in 1:n
        rows, cols = (3i - 2):(3i), (3j - 2):(3j)
        out[rows, cols] .= TensND.ti_average_matrix(view(M, rows, cols), nv)
    end
    return out
end

# The axis reaches us either as a plain 3-vector/tuple or as a TensND
# 1-tensor; its canonical components, whatever basis the vector is written in.
_alv_axis_components(axis::TensND.AbstractTens) = collect(TensND.canonical_components(axis))
_alv_axis_components(axis) = collect(axis)

function _alv_unit_axis3(axis)
    v = _alv_axis_components(axis)
    length(v) == 3 || throw(ArgumentError("ALV TI average: axis must have 3 components"))
    nrm = sqrt(sum(abs2, v))
    iszero(nrm) && throw(ArgumentError("ALV TI average: axis must be non-zero"))
    return v ./ nrm
end

"""
    _maybe_symmetrize_alv2(M, sym) -> Matrix

Order-2 counterpart of [`_maybe_symmetrize_alv`](@ref), for ``3n\\times 3n``
ALV matrices whose blocks are 2-tensors.
"""
@inline _maybe_symmetrize_alv2(M::AbstractMatrix, ::NoSymmetrize) = M
# An operator stored by blocks: the isotropic average read on its blocks (λ = tr/3);
# the transversely isotropic one on its full matrix, and kept full.
_maybe_symmetrize_alv2(R::VolterraOperator{<:TensISO{2}}, ::IsoSymmetrize) = R
_maybe_symmetrize_alv2(R::VolterraOperator, ::IsoSymmetrize) = _iso_part2(R)
_maybe_symmetrize_alv2(R::VolterraOperator, s::TISymmetrize) = VolterraOperator(_maybe_symmetrize_alv2(Matrix(R), s), R.grid)
_maybe_symmetrize_alv2(R::VolterraOperator{<:_PlaneClass}, ::TISymmetrize) = _plane_ti_error()
@inline _maybe_symmetrize_alv2(M::AbstractMatrix, ::IsoSymmetrize) =
    _iso_project_blocks3(M)
@inline _maybe_symmetrize_alv2(M::AbstractMatrix, sym::TISymmetrize) =
    _ti_project_blocks3(M, sym.axis)
