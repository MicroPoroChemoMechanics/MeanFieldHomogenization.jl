# =============================================================================
#  order2_alv.jl — order-2 (vector-tensor) aging linear viscoelasticity.
#
#  Mirrors the order-4 ALV machinery for second-order properties such as
#  thermal / electric conductivity, diffusivity, electrical permittivity,
#  etc.  All operators are stored as `(3n × 3n)` lower-block-triangular
#  matrices with 3×3 blocks (no Mandel scaling — the order-2 algebra is
#  matrix-direct).
#
#  Reproduces the order-2 `homogenize_visco(prop="Y", unitsize=3, …)`
#  workflow.
# =============================================================================

# ── Trapezoidal fillers for order-2 (3×3 block) kernels ─────────────────────
# Defined in trapezoidal.jl entry points; bodies live here for cohesion.

_fill_trapezoidal_order2_mat!(M::AbstractMatrix, law::AbstractViscoLaw, times::AbstractVector) =
    _fill_trapezoidal_blocks!(M, law, times, Val(3), identity)

# ── Iso order-2 parameter extraction (single scalar α per (i,j)) ───────────

"""
    iso_order2_params_from_blocks(M) -> α::Matrix

Decompose a ``3n\\times 3n`` block matrix whose every ``3\\times 3`` block is ``\\alpha_{ij}\\,\\boldsymbol{1}``
(iso 2-tensor) into the scalar ``n\\times n`` Volterra matrix ``\\alpha``.
"""
function iso_order2_params_from_blocks(M::AbstractMatrix)
    sz = size(M, 1)
    sz == size(M, 2) ||
        throw(ArgumentError("iso_order2_params_from_blocks: M must be square"))
    sz % 3 == 0 ||
        throw(ArgumentError("iso_order2_params_from_blocks: size $(sz) not divisible by 3"))
    n = sz ÷ 3
    # A third of the trace of each 3×3 block.
    blk(i) = (3 * (i - 1) + 1):(3 * i)
    return [tr(@view M[blk(i), blk(j)]) / 3 for i in 1:n, j in 1:n]
end

"""
    iso_order2_blocks_from_params(α::AbstractMatrix) -> Matrix

Inverse of [`iso_order2_params_from_blocks`](@ref): build a ``3n\\times 3n``
block matrix ``\\alpha_{ij}\\,\\boldsymbol{1}`` per block.
"""
function iso_order2_blocks_from_params(α::AbstractMatrix)
    n = size(α, 1)
    n == size(α, 2) ||
        throw(ArgumentError("iso_order2_blocks_from_params: α must be square"))
    return _add_iso_order2_blocks!(zeros(eltype(α), 3n, 3n), one(eltype(α)), α)
end

# M += w · (the 3n×3n matrix of the isotropic block λ), in place: λᵢⱼ 𝟏 on each
# 3×3 block, the other entries untouched.
function _add_iso_order2_blocks!(M::AbstractMatrix, w, λ::AbstractMatrix)
    @inbounds for j in axes(λ, 2), i in axes(λ, 1), k in 1:3
        M[3 * (i - 1) + k, 3 * (j - 1) + k] += w * λ[i, j]
    end
    return M
end

"""
    _is_iso_order2_block(M; tol = 1e-12) -> Bool

Return `true` if every ``3\\times 3`` block of `M` is ``\\alpha\\,\\boldsymbol{1}`` (iso 2-tensor in 3D).
"""
function _is_iso_order2_block(M::AbstractMatrix; tol::Real = 1.0e-12)
    sz = size(M, 1)
    sz == size(M, 2) || return false
    sz % 3 == 0 || return false
    n = sz ÷ 3
    iszero(n) && return true
    scale = max(maximum(abs, M), one(real(eltype(M))))
    abstol = tol * scale
    @inbounds for i in 1:n, j in 1:n
        r = 3 * (i - 1); c = 3 * (j - 1)
        a = (M[r + 1, c + 1] + M[r + 2, c + 2] + M[r + 3, c + 3]) / 3
        for k in 1:3, l in 1:3
            expected = (k == l) ? a : zero(a)
            abs(M[r + k, c + l] - expected) ≤ abstol || return false
        end
    end
    return true
end

# ── Hill order-2 kernel for iso ALV matrix + ellipsoidal inclusion ─────────
#
# Time-space decoupling: for an iso ALV matrix with conductivity α₀(t,t'),
#     P̃[block(i, j)] = α₀^{-vol}[i, j] · 𝐈^A
# where 𝐈^A is the purely geometric depolarization tensor of the ellipsoid
# (`tens_IA(ell)` in the canonical principal-axis frame, sums to 1).

"""
    hill_kernel_order2(ell, K_0_law::ALVProperty, times) -> Matrix

Build the discrete Hill kernel ``\\widetilde{\\boldsymbol{P}}`` (size ``3n\\times 3n``) for an
ellipsoidal inclusion in an isotropic ALV matrix.  Uses the time-space
decoupling formula ``[\\widetilde{\\boldsymbol{P}}]_{ij} = \\bigl(\\widetilde{k}_0^{-1^{\\circ}}\\bigr)_{ij}\\,\\boldsymbol{I}^{\\boldsymbol{A}}``,
with ``\\widetilde{\\boldsymbol{K}}_0 = \\widetilde{k}_0\\,\\boldsymbol{1}`` the discretized isotropic reference.
"""
function hill_kernel_order2(
        ell, K_0_law::ALVProperty,
        times::AbstractVector{<:Real}; kw...
    )
    return hill_kernel_order2_at(ell, _trapezoidal_relaxation(K_0_law, times, 3); kw...)
end

"""
    second_hill_kernel_order2(ell, K_0_law::ALVProperty, times) -> Matrix

Discrete ALV second Hill tensor kernel (size ``3n\\times 3n``) of an ellipsoidal
inclusion in an isotropic ALV matrix of conductivity law `K_0_law`:
``\\widetilde{\\boldsymbol{Q}} = \\widetilde{\\boldsymbol{K}}_0 - \\widetilde{\\boldsymbol{K}}_0\\stackrel{\\circ}{\\cdot}\\widetilde{\\boldsymbol{P}}\\stackrel{\\circ}{\\cdot}\\widetilde{\\boldsymbol{K}}_0``,
with ``\\widetilde{\\boldsymbol{P}}`` the [`hill_kernel_order2`](@ref); the order-2
counterpart of [`second_hill_kernel`](@ref).
"""
function second_hill_kernel_order2(
        ell, K_0_law::ALVProperty,
        times::AbstractVector{<:Real}; kw...
    )
    K_0 = _trapezoidal_relaxation(K_0_law, times, 3)
    return K_0 - K_0 * hill_kernel_order2_at(ell, K_0; kw...) * K_0
end

"""
    hill_kernel_order2_at(ell, K_0::AbstractMatrix) -> Matrix

Variant of [`hill_kernel_order2`](@ref) taking an already-discretized
``3n\\times 3n`` reference matrix instead of the matrix law — what the
differential scheme needs, its reference being the *running* effective
medium.  Same `_at` convention as the order-4 crack and layered-sphere
kernels.
"""
function hill_kernel_order2_at(ell, K_0::AbstractMatrix; kw...)
    # Off the isotropic class, the mean over the directions; it holds on the class
    # too, where the decoupling below is the cheaper and the exact one.
    _is_iso_order2_block(K_0) || return _hill_kernel_aniso(ell, K_0, Val(2); kw...)
    α_0 = iso_order2_params_from_blocks(K_0)
    α_0_inv = volterra_inverse(α_0; block_size = 1)
    # Canonical components: the 3n×3n matrices of the ALV algebra are written in
    # the canonical frame, and `tens_IA` is in the ellipsoid's. `components` read
    # it there, so a rotated ellipsoid was silently aligned with the axes.
    IA = TensND.canonical_components(Elasticity.tens_IA(ell))
    T = promote_type(eltype(α_0_inv), eltype(IA))
    return kron(Matrix{T}(α_0_inv), Matrix{T}(IA))   # block (i, j) = α⁻¹[i, j] I^A
end

# In the plane, any reference by the mean over the directions of the circle: the
# isotropy test above reads blocks of the space.
hill_kernel_order2_at(ell::Elasticity.Ellipsoid{2}, K_0::AbstractMatrix; kw...) = _hill_kernel_aniso(ell, K_0, Val(2); kw...)

# The order-2 ALV Hill kernel against an isotropic reference stored by its block λ,
# in the class of the geometry tensor 𝐈ᴬ of the inclusion: block k is λ⁻¹ ⊗ bₖ(𝐈ᴬ).
function _hill_kernel_order2_op(ell, K::VolterraOperator{<:TensISO{2, 3}}; kw...)
    λ⁻¹ = volterra_inverse(K.blocks[1]; block_size = 1)
    c, b = _depolarization_blocks(ell)
    return VolterraOperator(c, map(bₖ -> kron(λ⁻¹, Matrix(bₖ)), b), K.grid)
end
# A reference of another class: as the dense kernel reads it, by the decoupling when
# its values are isotropic and by the mean over the directions otherwise.
_hill_kernel_order2_op(ell, K::VolterraOperator; kw...) = VolterraOperator(hill_kernel_order2_at(ell, Matrix(K); kw...), K.grid)
# A transversely isotropic reference and a shape of its axis: over the polar angle alone.
function _hill_kernel_order2_op(ell::_AxialShape, K::VolterraOperator{<:_TI2Class}; kw...)
    M = Matrix(K)
    return _is_iso_order2_block(M) || !_shares_axis(K.class, ell) ? VolterraOperator(hill_kernel_order2_at(ell, M; kw...), K.grid) :
        _hill_kernel_order2_ti(ell, K; kw...)
end

# 𝐈ᴬ in the cheapest class that holds it: isotropic for a sphere; otherwise, being
# diagonal in the frame of the inclusion, transversely isotropic about one of its axes
# (a spheroid, whichever axis its semi-axes put apart) or orthotropic in that frame, each
# checked on the components; the full matrix when the frame is not orthonormal.
function _depolarization_blocks(ell)
    IA = Elasticity.tens_IA(ell)
    return _depolarization_blocks(IA, SMatrix{3, 3}(TensND.canonical_components(IA)), ell)
end
_depolarization_blocks(IA::TensISO{2, 3}, M, ell) = IA, TensND.symmetry_blocks(IA)
function _depolarization_blocks(IA, M, ell)
    # Components that do not compare (symbols) cannot be judged: kept full.
    is_hard_numeric(eltype(M)) || return DenseClass{2}(), (M,)
    for c in _frame_classes2(ell.basis)
        b = TensND.symmetry_blocks(c, M)
        maximum(abs, TensND.symmetry_matrix(c, b) - M) ≤ _CLASS_RTOL * maximum(abs, M) && return c, b
    end
    return DenseClass{2}(), (M,)
end
_frame_classes2(ℬ::TensND.OrthonormalBasis{3}) = (
    ntuple(k -> TensTI{2}(1.0, 1.0, Tuple(TensND.basis_vectors(ℬ, Val(:cov))[:, k])), 3)...,
    TensOrtho{2, 3, Float64}((1.0, 1.0, 1.0), ℬ),
)
_frame_classes2(ℬ) = ()

# A layered sphere has no Hill kernel: its contribution comes from the
# recurrence of `layered_alv_order2.jl`. Refused by name rather than through a
# `MethodError` of `tens_IA`, should a path ask for one.
hill_kernel_order2_at(::_LayeredALV, ::AbstractMatrix) = throw(
    ArgumentError(
        "a layered inclusion has no Hill kernel; its order-2 ALV contribution is " *
            "`property_contribution_alv`."
    )
)

# ── Generic order-2 ALV algebra (3n × 3n with block_size = 3) ──────────────

"""
    dilute_concentration_alv_order2(K_E, K_0, P) -> Matrix

Order-2 dilute concentration
``\\widetilde{\\boldsymbol{A}}^{\\mathrm{dil}} = (H\\,\\boldsymbol{1} + \\widetilde{\\boldsymbol{P}}\\stackrel{\\circ}{\\cdot}\\Delta\\widetilde{\\boldsymbol{K}})^{-1^{\\circ}}``,
``\\Delta\\widetilde{\\boldsymbol{K}} = \\widetilde{\\boldsymbol{K}}^{\\mathcal{E}} - \\widetilde{\\boldsymbol{K}}_0``,
all matrices ``3n\\times 3n``.
"""
function dilute_concentration_alv_order2(
        K_E::AbstractMatrix, K_0::AbstractMatrix,
        P::AbstractMatrix
    )
    _alg_check_dense("dilute_concentration_alv_order2", _DenseALV{3}(), K_E, K_0, P)
    return _alg_dilute_concentration(_DenseALV{3}(), K_E, K_0, P)
end

"""
    dilute_contribution_alv_order2(K_E, K_0, P) -> Matrix

Order-2 dilute contribution ``\\widetilde{\\boldsymbol{N}} = \\Delta\\widetilde{\\boldsymbol{K}}\\stackrel{\\circ}{\\cdot}\\widetilde{\\boldsymbol{A}}^{\\mathrm{dil}}``.
"""
function dilute_contribution_alv_order2(
        K_E::AbstractMatrix, K_0::AbstractMatrix,
        P::AbstractMatrix
    )
    _alg_check_dense("dilute_contribution_alv_order2", _DenseALV{3}(), K_E, K_0, P)
    return _alg_dilute_contribution(_DenseALV{3}(), K_E, K_0, P)
end

# ── Schemes ─────────────────────────────────────────────────────────────────

"""
    voigt_alv_order2(matrices, fractions) -> Matrix

Order-2 Voigt bound: ``\\widetilde{\\boldsymbol{K}}^{\\mathrm{hom}} = \\sum_i f_i\\,\\widetilde{\\boldsymbol{K}}_i``.
"""
function voigt_alv_order2(
        matrices::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector
    )
    _alg_check("voigt_alv_order2", matrices, fractions)
    isempty(matrices) && throw(ArgumentError("voigt_alv_order2: at least one phase required"))
    return _alg_voigt(_DenseALV{3}(), matrices, fractions)
end

"""
    reuss_alv_order2(matrices, fractions) -> Matrix

Order-2 Reuss bound: invert each compliance, average, invert back.
"""
function reuss_alv_order2(
        matrices::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector
    )
    _alg_check("reuss_alv_order2", matrices, fractions)
    isempty(matrices) && throw(ArgumentError("reuss_alv_order2: at least one phase required"))
    return _alg_reuss(_DenseALV{3}(), matrices, fractions)
end

"""
    dilute_alv_order2(K_0, contribs, fractions) -> Matrix

Order-2 Dilute scheme: ``\\widetilde{\\boldsymbol{K}}^{\\mathrm{hom}} = \\widetilde{\\boldsymbol{K}}_0 + \\sum_i f_i\\,\\widetilde{\\boldsymbol{N}}_i``.
"""
function dilute_alv_order2(
        K_0::AbstractMatrix,
        contribs::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector
    )
    _alg_check("dilute_alv_order2", contribs, fractions)
    return _alg_dilute(_DenseALV{3}(), K_0, contribs, fractions)
end

"""
    dilute_dual_alv_order2(K_0, contribs_compliance, fractions) -> Matrix

Order-2 DiluteDual: invert to compliance space, average, invert back.
"""
function dilute_dual_alv_order2(
        K_0::AbstractMatrix,
        contribs_compliance::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector
    )
    _alg_check("dilute_dual_alv_order2", contribs_compliance, fractions)
    return _alg_dilute_dual(_DenseALV{3}(), K_0, contribs_compliance, fractions)
end

"""
    mori_tanaka_alv_order2(K_0, A_duts, contribs, fractions, f_M) -> Matrix

Order-2 Mori-Tanaka:

```math
\\widetilde{\\boldsymbol{K}}^{\\mathrm{hom}} = \\widetilde{\\boldsymbol{K}}_0
  + \\Bigl(\\sum_i f_i\\,\\widetilde{\\boldsymbol{N}}_i\\Bigr)\\stackrel{\\circ}{\\cdot}
    \\Bigl(f_0\\,H\\,\\boldsymbol{1} + \\sum_j f_j\\,\\widetilde{\\boldsymbol{A}}_j^{\\mathrm{dil}}\\Bigr)^{-1^{\\circ}} .
```
"""
function mori_tanaka_alv_order2(
        K_0::AbstractMatrix,
        A_duts::AbstractVector{<:AbstractMatrix},
        contribs::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector, f_M::Real
    )
    _alg_check("mori_tanaka_alv_order2", A_duts, contribs, fractions)
    return _alg_mori_tanaka(_DenseALV{3}(), K_0, A_duts, contribs, fractions, f_M)
end

"""
    maxwell_alv_order2(K_0, contribs, fractions; H_0) -> Matrix

Order-2 Maxwell scheme.  `H_0` is the Hill kernel of the (matrix-only)
distribution shape — defaults to a sphere when not specified by
[`homogenize_alv_order2`](@ref).
"""
function maxwell_alv_order2(
        K_0::AbstractMatrix,
        contribs::AbstractVector{<:AbstractMatrix},
        fractions::AbstractVector;
        H_0::AbstractMatrix
    )
    _alg_check("maxwell_alv_order2", contribs, fractions)
    return _alg_maxwell(_DenseALV{3}(), K_0, contribs, fractions, H_0)
end

# ── Order-2 ALV pipeline (internal — dispatched from homogenize_alv) ───────

# The conductivity, dilute concentration and dilute contribution of one
# inclusion, as `_inclusion_alv_quantities` at order 4.
function _inclusion_alv2_quantities(geom, scheme, K_r_law, K_M_law, K_0::VolterraOperator, times)
    # In the class of each, as at order 4; one inverse for both quantities.
    K_r = _alv_phase_operator(K_r_law, K_0.grid)
    A = _dilute2_in_classes(K_r, geom, K_0)
    return K_r, A, (K_r - K_0) * A
end

# The dilute concentration of a phase of conductivity `K_r` and shape `geom` against
# the isotropic reference `K_0`: its Hill kernel in the class of the shape.
_dilute2_in_classes(K_r, geom, K_0) = _in_class_algebra(_alg_dilute_concentration, (K_r, K_0, _hill_kernel_order2_op(geom, K_0)), ())

# The bounds read the phase kernels alone, as at order 4.
_inclusion_alv2_quantities(geom, ::_ALVBound, K_r_law, K_M_law, K_0::VolterraOperator, times) =
    (_alv_phase_operator(K_r_law, K_0.grid), zero(K_0), zero(K_0))
_inclusion_alv2_quantities(s::_LayeredALV, scheme::_ALVBound, K_r_law, K_M_law, K_0::VolterraOperator, times) =
    (_layer_bound_alv2(scheme, s, times), zero(K_0), zero(K_0))

# No Hill kernel: the recurrence gives the concentration and the contribution
# of the whole sphere, and its layers the conductivity each bound averages (the
# phase law is a placeholder).
_inclusion_alv2_quantities(s::_LayeredALV, scheme, K_r_law, K_M_law, K_0::VolterraOperator, times) = (
    _layer_bound_alv2(scheme, s, times),
    gradient_gradient_concentration_alv(s, K_M_law, times),
    property_contribution_alv(s, K_M_law, times),
)

# The relaxation kernel a phase enters the order-2 schemes with. A layered
# sphere's law is a placeholder, its layers carrying the kernels: the reference
# kernel `K_ref` stands in for it.
_alv2_phase_kernel(geom, law, K_ref, times) = _trapezoidal_relaxation(law, times, 3)
_alv2_phase_kernel(::_LayeredALV, law, K_ref, times) = K_ref

"""
    _homogenize_alv_order2(rve, scheme, prop::Symbol; times) -> Matrix

Internal order-2 ALV calculation.  Reached from [`homogenize_alv`](@ref)
when the matrix property law samples to a ``3\\times 3`` / `TensND.AbstractTens{2,3}`
value.  Returns the effective ``\\widetilde{\\boldsymbol{K}}^{\\mathrm{hom}}`` of size ``3n\\times 3n``.

Supports iso ALV matrix + ellipsoidal inclusions of any aspect ratio.
The result is generally anisotropic (TI for spheroids, ortho for
triaxial ellipsoids).
"""
function _homogenize_alv_order2(
        rve::RVE, scheme::HomogenizationScheme,
        prop::Symbol; times::AbstractVector{<:Real}, kw...
    )
    m = matrix_name(scheme, rve)
    K_M_law = phase_property(rve, m, prop)
    K_M_law isa ALVProperty ||
        throw(ArgumentError("homogenize_alv_order2: matrix property $prop is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
    K_0 = _relaxation_operator(K_M_law, TimeGrid(times))
    f_M = volume_fraction(rve, m)

    # Crack families enter the schemes on the matrix through their resistivity, as
    # more phases of weight one; the other phases through their dilute quantities.
    crack_names = filter(name -> _is_crack_family(rve.amounts[name]), inclusion_phase_names(rve, m))
    cracks = [_alv2_crack_terms(rve, name, K_M_law, K_0, times) for name in crack_names]
    incl_names = setdiff(inclusion_phase_names(rve, m), crack_names)
    # `fractions` must carry whatever element type the RVE amounts store —
    # typically `Float64` but also `ForwardDiff.Dual` for autodiff
    # sensitivities via `set_param(rve, AmountParameter(...), Dual(...))`.
    # A hard-coded `Float64[]` here silently breaks AD through volume
    # fractions in this order-2 (conductivity/diffusion) path, unlike the
    # order-4 path which already promotes correctly (`homogenize_alv.jl`).
    T_amount = isempty(incl_names) ? Float64 :
        promote_type((typeof(_amount_value(rve, n)) for n in incl_names)...)

    # The per-phase blocks are computed BEFORE their containers are typed:
    # their element type is not implied by the matrix law either.
    # Differentiating with respect to a phase property (through `K_r`) or an
    # inclusion geometry (through the Hill kernel `P_r`, hence `A_dut` /
    # `N_dut`) makes them `Dual` while `K_0` stays `Float64`, and a container
    # typed from `eltype(K_0)` alone rejects them on `push!` — the same trap
    # as the hard-coded `Float64[]` documented above for `fractions`.
    per_phase = map(incl_names) do name
        ph = rve.phases[name]
        K_r_law = phase_property(rve, name, prop)
        K_r_law isa ALVProperty ||
            throw(ArgumentError("homogenize_alv_order2: phase $name property is neither a viscoelastic law, a relaxation operator nor an elastic tensor"))
        # `symmetrize` is honored on the dilute quantities, exactly as the
        # order-4 pipeline does (`homogenize_alv.jl`), and with the order-2
        # projector: the blocks here are 2-tensors, not 6×6 Mandel blocks.
        sym = phase_symmetrize(rve, name)
        K_r, A_dut, N_dut = _inclusion_alv2_quantities(
            ph.geometry, scheme, K_r_law, K_M_law, K_0, times
        )
        return (
            K_r = K_r, sym = sym,
            A_dut = _maybe_symmetrize_alv2(A_dut, sym),
            N_dut = _maybe_symmetrize_alv2(N_dut, sym),
        )
    end
    T_block = isempty(per_phase) ? eltype(K_0) :
        promote_type(
            eltype(K_0),
            (
                promote_type(eltype(q.K_r), eltype(q.A_dut), eltype(q.N_dut))
                for q in per_phase
            )...
        )

    fractions = T_amount[_amount_value(rve, name) for name in incl_names]
    # Operators stored by blocks, or full matrices (a layered sphere's).
    K_phases = AbstractMatrix[K_0]
    # The orientation average of each entry of `K_phases`, for the bounds.
    phase_syms = AbstractSymmetrize[phase_symmetrize(rve, m)]
    A_duts = AbstractMatrix[]
    contribs = AbstractMatrix[]
    for q in per_phase
        push!(K_phases, q.K_r)
        push!(phase_syms, q.sym)
        push!(A_duts, q.A_dut)
        push!(contribs, q.N_dut)
    end

    return _homogenize_alv2_dispatch(
        rve, scheme, prop, times,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, m; phase_syms, cracks, kw...
    )
end

# The terms of a crack family in the schemes on the matrix, as at order 4: its
# resistivity ΔR̃ = (4π/3) ε sym(R̃) (π ε for a ribbon) as the concentration
# ΔR̃ ∘ K̃₀ and the conductivity contribution −K̃₀ ∘ ΔR̃ ∘ K̃₀ of a phase of weight
# one (the density is in it). Voigt and Reuss pass them over, a crack having no
# volume.
function _alv2_crack_terms(rve, name, K_M_law, K_0, times)
    ph = rve.phases[name]
    ph.geometry isa MFH_Core.AbstractCrack ||
        throw(ArgumentError("homogenize_alv_order2: phase $name has CrackDensity but geometry $(typeof(ph.geometry)) is not a crack"))
    R̃ = inverse_property_contribution_alv(ph.geometry, K_M_law, times; α_interface = get(ph.properties, :α_interface, nothing))
    ΔR = _maybe_symmetrize_alv2(delta_inverse_property_alv(ph.geometry, R̃, rve.amounts[name].value), phase_symmetrize(rve, name))
    return (A = ΔR * K_0, N = -(K_0 * ΔR * K_0))
end

# The concentrations, the contributions and the weights of the phases with the
# crack families after them.
_alv2_with_cracks(A_duts, contribs, fractions, kw) = (
    vcat(A_duts, [c.A for c in kw[:cracks]]),
    vcat(contribs, [c.N for c in kw[:cracks]]),
    vcat(fractions, fill(one(eltype(fractions)), length(kw[:cracks]))),
)

# Dispatch table for order-2 schemes.

# A scheme without an order-2 method is refused by name, not with a
# `MethodError` on this internal function.
function _homogenize_alv2_dispatch(
        ::RVE, scheme::HomogenizationScheme, ::Symbol, ::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    throw(
        ArgumentError(
            "$(nameof(typeof(scheme))) has no order-2 (conduction, diffusion) ALV " *
                "implementation; Voigt, Reuss, Dilute, DiluteDual, MoriTanaka, Maxwell, " *
                "PonteCastanedaWillis, SelfConsistent, AsymmetricSelfConsistent and DifferentialScheme have one."
        )
    )
end

function _homogenize_alv2_dispatch(
        ::RVE, ::Voigt, ::Symbol, ::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; phase_syms, kw...
    )
    # Each phase property averaged over its orientation distribution.
    Ks = map(_maybe_symmetrize_alv2, K_phases, phase_syms)
    return _in_class_algebra((a, Ks) -> _alg_voigt(a, Ks, [f_M; fractions]), (), (Ks,))
end

function _homogenize_alv2_dispatch(
        ::RVE, ::Reuss, ::Symbol, ::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; phase_syms, kw...
    )
    fs = [f_M; fractions]
    # The resistivity of each phase is averaged over its orientation
    # distribution, not its conductivity: the bound averages resistivities.
    Rs = map((K, sym) -> _maybe_symmetrize_alv2(inv(K), sym), K_phases, phase_syms)
    return _in_class_algebra((a, Rs) -> _alg_inv(a, _alg_voigt(a, Rs, fs)), (), (Rs,))
end

function _homogenize_alv2_dispatch(
        ::RVE, ::Dilute, ::Symbol, ::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    _, Ns, fs = _alv2_with_cracks(A_duts, contribs, fractions, kw)
    return _in_class_algebra((a, K₀, Ns) -> _alg_dilute(a, K₀, Ns, fs), (K_0,), (Ns,))
end

function _homogenize_alv2_dispatch(
        ::RVE, ::DiluteDual, ::Symbol, ::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    # The dual scheme accumulates in RESISTIVITY space, but `contribs`
    # carries the conductivity contributions Ñ.  Map them with the exact
    # identity (the order-2 twin of the order-4 rule in
    # `homogenize_alv.jl`) before averaging:
    #     R̃_r = −R̃_0 ∘ Ñ_r ∘ R̃_0 ,   R̃_0 = K̃_0^{-vol} ,
    # which is `(R_r − R_0) ∘ B̃^dil` written out.  Returning the
    # relaxation-side `dilute_alv_order2` here instead — as this dispatch
    # used to — made `DiluteDual` a silent alias of `Dilute`.
    # A crack's contribution maps back to its resistivity ΔR̃ exactly.
    _, Ns, fs = _alv2_with_cracks(A_duts, contribs, fractions, kw)
    R_0 = inv(K_0)
    contribs_R = [-(R_0 * N̄ * R_0) for N̄ in Ns]
    return _in_class_algebra((a, K₀, Hs) -> _alg_dilute_dual(a, K₀, Hs, fs), (K_0,), (contribs_R,))
end

function _homogenize_alv2_dispatch(
        ::RVE, ::MoriTanaka, ::Symbol, ::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    As, Ns, fs = _alv2_with_cracks(A_duts, contribs, fractions, kw)
    return _in_class_algebra((a, K₀, As, Ns) -> _alg_mori_tanaka(a, K₀, As, Ns, fs, f_M), (K_0,), (As, Ns))
end

function _homogenize_alv2_dispatch(
        rve::RVE, scheme::Maxwell, ::Symbol,
        times::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    # The Hill kernel of the distribution shape the RVE declares, as at order
    # 4 and in the elastic scheme; it used to be a sphere whatever the RVE said.
    H_0 = _hill_kernel_order2_op(Schemes.distribution_shape(rve, scheme).shape, K_0)
    _, Ns, fs = _alv2_with_cracks(A_duts, contribs, fractions, kw)
    return _in_class_algebra((a, K₀, H, Ns) -> _alg_maxwell(a, K₀, Ns, fs, H), (K_0, H_0), (Ns,))
end

# Ponte Castañeda–Willis: the Maxwell formula on the shape of a uniform
# distribution, as at order 4.
function _homogenize_alv2_dispatch(
        rve::RVE, scheme::PonteCastanedaWillis, ::Symbol,
        times::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    dist = Schemes.distribution_shape(rve, scheme)
    dist isa UniformDistribution ||
        throw(ArgumentError("PCW-ALV: only UniformDistribution is currently supported"))
    H_d = _hill_kernel_order2_op(dist.shape, K_0)
    _, Ns, fs = _alv2_with_cracks(A_duts, contribs, fractions, kw)
    return _in_class_algebra((a, K₀, H, Ns) -> _alg_maxwell(a, K₀, Ns, fs, H), (K_0, H_d), (Ns,))
end

function _homogenize_alv2_dispatch(
        rve::RVE, sc::SelfConsistent, prop::Symbol,
        times::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    return _alv_sc_solve(sc, Val(2), rve, prop; times, matrix, sc.options...)
end

function _homogenize_alv2_dispatch(
        rve::RVE, asc::AsymmetricSelfConsistent, prop::Symbol,
        times::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    return _alv_sc_solve(asc, Val(2), rve, prop; times, matrix, asc.options...)
end

function _homogenize_alv2_dispatch(
        rve::RVE, sch::DifferentialScheme, prop::Symbol,
        times::AbstractVector,
        K_0, K_phases, A_duts, contribs,
        fractions, f_M, K_M_law, matrix::Symbol; kw...
    )
    return differential_alv_order2(
        rve, prop; times = times, matrix = matrix,
        _diff_alv_options(sch)...
    )
end
