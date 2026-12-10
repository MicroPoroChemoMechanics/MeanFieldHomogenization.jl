# =============================================================================
#  hill_alv.jl: the aging Hill kernel of an ellipsoidal inclusion, its entry
#  points and the closed form against an isotropic reference.
#
#  Against an isotropic reference, time and space decouple:
#
#      P̃ = (λ + 2μ)⁻¹ ⊗ 𝕌ᴬ + μ⁻¹ ⊗ (𝕍ᴬ − 𝕌ᴬ),
#
#  the inverses being those of Volterra of the longitudinal and shear kernels
#  (the two eigenvalues of the acoustic operator) and 𝕌ᴬ, 𝕍ᴬ the geometric
#  tensors of the elastic theory (`tens_UA`, `tens_VA`)
#  [@barthelemyIJSS2016, §4 ; @barthelemyIJES2019, App. A]. Against any other
#  reference the kernel is the mean over the directions of
#  `hill_alv_aniso.jl`, taken over the polar angle alone when the reference is
#  transversely isotropic about the axis of the shape (`hill_alv_ti.jl`).
# =============================================================================

# The relative tolerance of the rule over the directions, on the instantaneous
# blocks of the kernel.
const _ALV_HILL_RTOL = 1.0e-8

"""
    hill_kernel(ell, C0_law::ALVProperty, times::AbstractVector{<:Real}; rtol, nodes) -> Matrix

Discrete ALV Hill kernel of the inclusion `ell` (an ellipsoid, or an infinite
cylinder) in the reference medium of relaxation law `C0_law`: the
``6n\\times 6n`` lower-block-triangular matrix, ``n`` = `length(times)`, in the
Kelvin-Mandel blocks of [`trapezoidal_matrix`](@ref).

Against an **isotropic** reference, time and space decouple
([theory](@ref th-viscoelasticity)): with ``(\\alpha, \\beta) = (3k, 2\\mu)`` the
``n\\times n`` kernels of the law, ``J_{\\mathrm{long}}`` and
``J_{\\mathrm{shear}}`` the scalar Volterra inverses of the longitudinal kernel
``(\\alpha + 2\\beta)/3`` and of the shear kernel ``\\beta/2`` (the two
eigenvalues of the acoustic tensor),

``[\\widetilde{\\mathbb{P}}]_{ij} = (J_{\\mathrm{long}})_{ij}\\,\\mathbb{U}^{\\boldsymbol{A}} + (J_{\\mathrm{shear}})_{ij}\\,(\\mathbb{V}^{\\boldsymbol{A}} - \\mathbb{U}^{\\boldsymbol{A}})``,

with the geometric tensors [`tens_UA`](@ref) and [`tens_VA`](@ref).

Against **any other** reference the kernel is the mean over the directions
``\\underline{\\zeta}`` of the unit sphere of
``\\underline{\\xi}\\stackrel{s}{\\otimes}(\\underline{\\xi}\\cdot\\mathbb{C}_0\\cdot\\underline{\\xi})^{-1^{\\circ}}\\stackrel{s}{\\otimes}\\underline{\\xi}``,
``\\underline{\\xi} = \\boldsymbol{A}^{-1}\\cdot\\underline{\\zeta}``, computed by
quadrature ([theory](@ref th-visco-hill-aniso)): over the polar angle alone for
a transversely isotropic reference and a spheroid or a circular cylinder of the
same axis, over the half sphere otherwise. The kernel then has the minor
symmetries only. The rule is refined until the instantaneous blocks meet the
relative tolerance `rtol` (default `$(_ALV_HILL_RTOL)`), unless `nodes` gives
its number of nodes per panel; both keywords are ignored for an isotropic
reference. The instantaneous moduli must be positive definite.
"""
function hill_kernel(ell, C0_law::ALVProperty, times::AbstractVector{<:Real}; kw...)
    R_M = _trapezoidal_relaxation(C0_law, times, 6)
    _is_iso_block(R_M) && return _hill_kernel_iso(ell, R_M)
    return Matrix(_hill_operator_off_iso(ell, _relaxation_operator(C0_law, TimeGrid(times)), R_M; kw...))
end

# Steps 2-6 on the 6n×6n RELAXATION matrix of the iso reference (step 1: the
# trapezoidal compliance inverted if the law is in `:creep` mode).
function _hill_kernel_iso(ell, R_M::AbstractMatrix)
    # 2-4. The longitudinal and shear Volterra inverses of the reference.
    J_long, J_shear = _alv_iso_inverses(R_M)
    # 5. Geometric 4-tensors of the inclusion in Mandel form.
    U_M = TensND.mandel(TensND.canonical_components(tens_UA(ell)); symmetrize = true)
    D_M = TensND.mandel(TensND.canonical_components(tens_VA(ell)); symmetrize = true) - U_M
    # 6. Assemble.
    return _alv_hill_blocks(J_long, J_shear, U_M, D_M)
end

"""
    second_hill_kernel(ell, C0_law::ALVProperty, times) -> Matrix

Discrete ALV second Hill tensor kernel of the inclusion `ell` in an
**isotropic** ALV matrix described by `C0_law`, the counterpart of
[`second_hill_tensor`](@ref) with the double contractions replaced by
Volterra products:

```math
\\widetilde{\\mathbb{Q}} = \\widetilde{\\mathbb{C}}_0
- \\widetilde{\\mathbb{C}}_0\\stackrel{\\circ}{:}\\widetilde{\\mathbb{P}}\\stackrel{\\circ}{:}\\widetilde{\\mathbb{C}}_0 ,
```

``\\widetilde{\\mathbb{C}}_0`` being the relaxation kernel of the matrix (a creep
law is inverted first) and ``\\widetilde{\\mathbb{P}}`` the [`hill_kernel`](@ref) built
on it. Same ``6n\\times 6n`` lower-block-triangular Mandel layout as
`trapezoidal_matrix`; for a law constant in time each diagonal block is the
elastic ``\\mathbb{Q}``.
"""
function second_hill_kernel(ell, C0_law::ALVProperty, times::AbstractVector{<:Real}; kw...)
    R_M = _trapezoidal_relaxation(C0_law, times, 6)
    return R_M - R_M * hill_kernel(ell, C0_law, times; kw...) * R_M
end

# The longitudinal ``(\alpha + 2\beta)/3`` and shear ``\beta/2`` Volterra
# inverses of an isotropic block matrix: what its Hill kernel is made of. A reference
# off the isotropic class is refused: reading (α, β) off it would project it there
# without a word, and the ALV Hill kernel is known against an isotropic one only.
function _alv_iso_inverses(C::AbstractMatrix)
    _is_iso_block(C) || _alv_hill_iso_error()
    α, β = iso_params_from_blocks(C)
    return volterra_inverse(@.((α + 2 * β) / 3); block_size = 1), volterra_inverse(β ./ 2; block_size = 1)
end
# A dense operator of the plane: those of its isotropic class, when it belongs to it.
_alv_iso_inverses(R::VolterraOperator{<:DenseClass{4, 2}}) =
    _is_iso_block(R) ? _alv_iso_inverses(convert_class(R, _ISO4_PLANE)) : _alv_hill_iso_error()
_alv_hill_iso_error() = throw(
    ArgumentError(
        "the ALV Hill kernel is known against an isotropic reference only, and this one " *
            "is not; for a scheme on the running estimate, every phase must keep it " *
            "isotropic (a sphere of isotropic behavior, a layered sphere, or symmetrize = :iso)"
    )
)

# The ALV Hill kernel of an ellipsoid of geometry tensors `U_M`, `D_M = V_M - U_M`
# against an isotropic reference: block (i, j) is J_long[i, j] U_M + J_shear[i, j] D_M.
# Both inverses are lower triangular, so the blocks above the diagonal vanish.
function _alv_hill_blocks(J_long, J_shear, U_M, D_M)
    P = kron(J_long, U_M)
    P .+= kron(J_shear, D_M)
    return P
end

# The ALV Hill kernel against an isotropic reference stored by its blocks (α, β),
# built in the class of the geometry tensors of the inclusion (transversely
# isotropic about the axis of a spheroid, isotropic for a sphere): block k is
# J_long ⊗ uₖ + J_shear ⊗ dₖ, uₖ and dₖ the blocks of 𝕌ᴬ and 𝕍ᴬ − 𝕌ᴬ.
function _hill_kernel_op(ell, R::VolterraOperator{<:TensISO{4}}; kw...)
    J_long, J_shear = _alv_iso_inverses(R)
    return _hill_kernel_op(ell, J_long, J_shear, R.grid)
end
function _hill_kernel_op(ell, J_long::AbstractMatrix, J_shear::AbstractMatrix, grid::TimeGrid)
    U = tens_UA(ell)
    c = _class_of(U)
    u = _value_blocks(c, U)
    d = map(-, _value_blocks(c, tens_VA(ell)), u)
    return VolterraOperator(c, map((uₖ, dₖ) -> kron(J_long, Matrix(uₖ)) + kron(J_shear, Matrix(dₖ)), u, d), grid)
end
# The two inverses of an isotropic reference, read on its blocks (α, β): the
# longitudinal modulus λ + 2μ = (α + (d − 1) β)/d in dimension d (α = d k, k the
# bulk modulus of the space, β = 2μ) and the shear modulus β/2.
function _alv_iso_inverses(R::VolterraOperator{<:TensISO{4, d}}) where {d}
    α, β = R.blocks
    return volterra_inverse(@.((α + (d - 1) * β) / d); block_size = 1), volterra_inverse(β ./ 2; block_size = 1)
end

# A reference of another class: the decoupling when its values are isotropic, as
# the dense kernel reads them (both hold there; the closed form is the cheaper
# and the exact one), and the mean over the directions otherwise.
function _hill_kernel_op(ell, R::VolterraOperator; kw...)
    M = Matrix(R)
    return _is_iso_block(M) ? VolterraOperator(_hill_kernel_iso(ell, M), R.grid) : _hill_operator_off_iso(ell, R, M; kw...)
end
# Off the isotropic class: over the half sphere of the directions; over the polar
# angle alone for a transversely isotropic reference and a shape of its axis
# (the method of `hill_alv_ti.jl`).
_hill_operator_off_iso(ell, R::VolterraOperator, M::AbstractMatrix; kw...) = _hill_operator_aniso(ell, R, M, Val(4); kw...)
# In the plane, whose full matrices the dense kernel does not read: the decoupling
# when the operator belongs to the isotropic class of the plane.
function _hill_kernel_op(ell, R::VolterraOperator{<:DenseClass{4, 2}}; kw...)
    R_iso, failure = _converted(R, _ISO4_PLANE, _CLASS_RTOL)
    return failure === nothing ? _hill_kernel_op(ell, R_iso) : _hill_operator_aniso(ell, R, Matrix(R), Val(4); kw...)
end
