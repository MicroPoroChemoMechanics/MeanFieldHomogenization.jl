# =============================================================================
#  biot.jl — poroelastic upscaling of a saturated porous or fractured medium
#  whose solid phase is *homogeneous*.
#
#  Given the drained homogenized stiffness `C_hom` (whatever scheme produced
#  it) and the solid stiffness `C_s`, microporomechanics closes the poroelastic
#  constitutive law
#
#      Σ̇ = C_hom : Ė - ṗ B          φ̇ = B : Ė + ṗ / M
#
#  entirely: both `B` and `M` follow from `C_hom`, `C_s` and the Lagrangian
#  porosity `φ`, without any additional homogenization step.  These are the
#  poroelastic relations quoted as eq. (2) of
#  Barthélémy & Daniel (ARMA 2011).
#
#  The whole file is pure tensor algebra on TensND objects — no Eshelby
#  problem, no scheme — so it is type-generic (Float64, BigFloat,
#  ForwardDiff.Dual, ComplexF64, SymPyPythonCall.Sym) for free.
# =============================================================================

"""
    biot_tensor(C_hom, C_s) -> AbstractTens{2}

**Biot tensor** ``\\boldsymbol{B}`` of a porous medium with a *homogeneous* solid
phase of stiffness `C_s`, from its drained homogenized stiffness `C_hom`:

```math
\\boldsymbol{B} = \\boldsymbol{1} : \\left(\\mathbb{I} - \\mathbb{S}_{\\mathrm s} :
\\mathbb{C}^{\\mathrm{hom}}\\right), \\qquad \\mathbb{S}_{\\mathrm s} = \\mathbb{C}_{\\mathrm s}^{-1}.
```

``\\boldsymbol{B}`` is the tensor appearing in the poroelastic law
``\\dot{\\boldsymbol{\\Sigma}} = \\mathbb{C}^{\\mathrm{hom}} : \\dot{\\boldsymbol{E}} -
\\dot p\\,\\boldsymbol{B}``; it is generally **anisotropic** even when the solid is
isotropic, because the pore space is not.

Two limits are worth remembering as checks: a homogeneous medium
(`C_hom == C_s`) gives ``\\boldsymbol{B} = \\boldsymbol{0}``, and a vanishing drained
stiffness gives ``\\boldsymbol{B} = \\boldsymbol{1}``. For an isotropic medium
the tensor collapses to ``b\\,\\boldsymbol{1}`` with the familiar
``b = 1 - k^{\\mathrm{hom}}/k_{\\mathrm s}``.

!!! note "Homogeneous solid phase only"
    These relations rest on the solid phase having *uniform* elastic
    properties. A medium with two distinct solid constituents needs the full
    Levin/eigenstrain approach instead, and `C_s` is then not defined.

Pass the solid **stiffness**, not its compliance — the inverse is taken
internally. Computing several poroelastic parameters at once is cheaper through
[`poroelastic_parameters`](@ref), which inverts `C_s` only once.

See also [`inverse_biot_modulus`](@ref MeanFieldHomogenization.Poromechanics.inverse_biot_modulus), [`undrained_stiffness`](@ref),
[`terzaghi_stress`](@ref).
"""
biot_tensor(
    C_hom::TensND.AbstractTens{4}, C_s::TensND.AbstractTens{4}
) = _biot_tensor(C_hom, inv(C_s))

# Primitive taking the solid *compliance*, so that a caller holding `s_s`
# already (every function below, and the Gauss-point materials) never inverts
# `C_s` twice.
function _biot_tensor(
        C_hom::TensND.AbstractTens{4}, s_s::TensND.AbstractTens{4}
    )
    T = promote_type(eltype(C_hom), eltype(s_s))
    dim = Val(TensND.dimension(C_hom))
    Id2 = TensND.tens_Id2(dim, Val(T))
    Id4 = TensND.tens_Id4(dim, Val(T))
    return Id2 ⊡ (Id4 - s_s ⊡ C_hom)
end

"""
    inverse_biot_modulus(C_s, B, φ; k_f = nothing) -> Number

Inverse **Biot modulus** ``1/M`` (also written ``1/N``) of a porous medium with
a homogeneous solid phase:

```math
\\frac{1}{M} = \\boldsymbol{1} : \\mathbb{S}_{\\mathrm s} : \\left(\\boldsymbol{B} -
\\varphi\\,\\boldsymbol{1}\\right).
```

`φ` is the **Lagrangian porosity** of the connected pore space in the reference
configuration — the volume fraction actually occupied by the fluid, which for a
fractured medium is the *crack* volume fraction ``\\sum_i (4\\pi/3)\\,\\varepsilon_i\\,
\\omega_i`` (crack density ``\\varepsilon_i``, aspect ratio ``\\omega_i``) and therefore depends on the current apertures rather than on the
RVE alone (see [`pore_volume_fraction`](@ref)).

For an isotropic medium this reduces to the textbook ``1/M = (b -
\\varphi)/k_{\\mathrm s}``.

!!! note "Compressible saturating fluid"
    Without `k_f` the pore fluid is **incompressible**, the setting of
    [barthelemyARMA2011](@citet). A fluid of finite bulk modulus
    ``k_{\\mathrm f}``, given as the keyword `k_f`, adds the storage term
    ``\\varphi/k_{\\mathrm f}``:

    ```math
    \\frac{1}{M} = \\boldsymbol{1} : \\mathbb{S}_{\\mathrm s} :
    (\\boldsymbol{B} - \\varphi\\,\\boldsymbol{1}) + \\frac{\\varphi}{k_{\\mathrm f}} .
    ```

    The distinction is not cosmetic: with an incompressible fluid and a
    *compressible* solid the fluid is effectively stiffer than the grains, and
    the Skempton coefficient then exceeds one (see [`skempton_tensor`](@ref)).
    With the fluid modulus, [`undrained_stiffness`](@ref) is the stiffness of
    the saturated medium at low frequency, when the pressure of the fluid
    equilibrates between all the pores: the anisotropic form of Gassmann's
    relation, which follows from the poroelastic law above.

The *inverse* is the primitive rather than ``M`` itself because it is the
quantity that stays finite: an incompressible solid phase gives ``1/M = 0``,
i.e. ``M = \\infty``. [`biot_modulus`](@ref) returns `Inf` in that case, which
is correct but not something to feed to a linear solver.

See also [`biot_tensor`](@ref), [`biot_modulus`](@ref),
[`poroelastic_parameters`](@ref).
"""
inverse_biot_modulus(
    C_s::TensND.AbstractTens{4}, B::TensND.AbstractTens{2}, φ::Number; k_f = nothing
) = _inverse_biot_modulus(inv(C_s), B, φ, k_f)

function _inverse_biot_modulus(
        s_s::TensND.AbstractTens{4}, B::TensND.AbstractTens{2}, φ::Number, k_f = nothing
    )
    T = promote_type(eltype(s_s), eltype(B), typeof(φ))
    Id2 = TensND.tens_Id2(Val(TensND.dimension(s_s)), Val(T))
    return _with_fluid(Id2 ⊡ s_s ⊡ (B - φ * Id2), φ, k_f)
end

# The storage of the fluid: none for an incompressible one (the value is then
# exactly that of the solid alone), φ/k_f otherwise.
_with_fluid(invM, φ, ::Nothing) = invM
_with_fluid(invM, φ, k_f) = invM + φ / k_f

"""
    biot_modulus(C_s, B, φ; k_f = nothing) -> Number

Biot modulus ``M = 1/(1/M)``, the reciprocal of
[`inverse_biot_modulus`](@ref MeanFieldHomogenization.Poromechanics.inverse_biot_modulus).

Returns `Inf` for an incompressible solid phase (``1/M = 0``). Prefer
[`inverse_biot_modulus`](@ref MeanFieldHomogenization.Poromechanics.inverse_biot_modulus) wherever the value is assembled into a system
matrix.
"""
biot_modulus(
    C_s::TensND.AbstractTens{4}, B::TensND.AbstractTens{2}, φ::Number; k_f = nothing
) = inv(inverse_biot_modulus(C_s, B, φ; k_f))

"""
    poroelastic_parameters(C_hom, C_s, φ; k_f = nothing) -> NamedTuple

Every poroelastic parameter of a saturated medium with a homogeneous solid
phase, in one pass:

```julia
(; B, inverse_modulus, modulus)
```

with `B` the [`biot_tensor`](@ref), `inverse_modulus` the
[`inverse_biot_modulus`](@ref MeanFieldHomogenization.Poromechanics.inverse_biot_modulus) ``1/M`` and `modulus` its reciprocal ``M``.

`C_s` is inverted **once**, which is why this is the entry point the
Gauss-point materials use rather than the three functions separately. `k_f`
is the bulk modulus of the saturating fluid, incompressible when absent
([`inverse_biot_modulus`](@ref MeanFieldHomogenization.Poromechanics.inverse_biot_modulus)).

```jldoctest
julia> using MeanFieldHomogenization, TensND

julia> C_s = TensISO{3}(3 * 20.0, 2 * 12.0);   # k_s = 20, μ_s = 12

julia> rve = RVE();

julia> add_phase!(rve, :M, Ellipsoid(1.0), Dict(:C => C_s); fraction = :rest);

julia> add_phase!(rve, :P, Ellipsoid(1.0), Dict(:C => TensISO{3}(1.0e-9, 1.0e-9));
                  fraction = 0.2);

julia> par = poroelastic_parameters(homogenize(rve, MoriTanaka()), C_s, 0.2);

julia> round(par.B[1, 1], digits = 4)   # b = 1 - k_MT/k_s = 1 - 12.8/20
0.36
```
"""
function poroelastic_parameters(
        C_hom::TensND.AbstractTens{4}, C_s::TensND.AbstractTens{4}, φ::Number; k_f = nothing
    )
    s_s = inv(C_s)
    B = _biot_tensor(C_hom, s_s)
    invM = _inverse_biot_modulus(s_s, B, φ, k_f)
    return (B = B, inverse_modulus = invM, modulus = inv(invM))
end

# The same relations on Kelvin–Mandel components (the square matrices of the
# stiffnesses, of size 6 in space and 3 in the plane, and the vector of the
# Biot tensor), for callers that evaluate them inside nested dual numbers, as
# the laws of MaterialLaws do, where the tensor path costs minutes of
# compilation. Both stiffnesses being symmetric, 𝟏 : (𝕀 − 𝕊ₛ : ℂ) is 𝟏 − ℂ 𝕊ₛ 𝟏.
function poroelastic_parameters(C_hom::StaticMatrix{N, N}, C_s::StaticMatrix{N, N}, φ::Number; k_f = nothing) where {N}
    s_s = inv(C_s)
    T = promote_type(eltype(C_hom), eltype(s_s), typeof(φ))
    # the identity: ones on the d normal components, N = d(d + 1)/2
    d = TensND.mandel_dimension(N)
    𝟏 = SVector{N, T}(ntuple(i -> i ≤ d ? one(T) : zero(T), Val(N)))
    B = 𝟏 - C_hom * (s_s * 𝟏)
    invM = _with_fluid(transpose(𝟏) * (s_s * (B - φ * 𝟏)), φ, k_f)
    return (B = B, inverse_modulus = invM, modulus = inv(invM))
end

"""
    undrained_stiffness(C_hom, B, M) -> AbstractTens{4}

**Undrained** stiffness ``\\mathbb{C}^{\\mathrm u} = \\mathbb{C}^{\\mathrm{hom}} +
M\\,\\boldsymbol{B} \\otimes \\boldsymbol{B}``.

It is the tangent stiffness of the closed system, obtained by eliminating ``p``
from the poroelastic law under the undrained condition ``\\dot\\varphi = 0``.
`M = Inf` (incompressible solid *and* fluid) makes the result infinite, which
is the correct statement that no volume change is possible.

See also [`drained_stiffness`](@ref), [`skempton_tensor`](@ref).
"""
function undrained_stiffness(
        C_hom::TensND.AbstractTens{4}, B::TensND.AbstractTens{2}, M::Number
    )
    return C_hom + M * (B ⊗ B)
end

"""
    drained_stiffness(C_u, B, M) -> AbstractTens{4}

Inverse of [`undrained_stiffness`](@ref): recover the drained stiffness
``\\mathbb{C}^{\\mathrm{hom}} = \\mathbb{C}^{\\mathrm u} - M\\,\\boldsymbol{B} \\otimes
\\boldsymbol{B}`` from an undrained measurement.
"""
function drained_stiffness(
        C_u::TensND.AbstractTens{4}, B::TensND.AbstractTens{2}, M::Number
    )
    return C_u - M * (B ⊗ B)
end

"""
    skempton_tensor(C_hom, B, M) -> AbstractTens{2}

**Skempton tensor** ``\\boldsymbol{B}^{\\mathrm{sk}} = M\\,\\boldsymbol{B} : \\mathbb{S}^{\\mathrm u}`` (``\\mathbb{S}^{\\mathrm u} = (\\mathbb{C}^{\\mathrm u})^{-1}``), which gives
the pore pressure built up by an undrained stress increment:

```math
p = -\\,\\boldsymbol{B}^{\\mathrm{sk}} : \\boldsymbol{\\Sigma} .
```

Under isotropic compression ``\\boldsymbol{\\Sigma} = -p_0\\,\\boldsymbol{1}``
this yields ``p = p_0\\,\\mathrm{tr}\\,\\boldsymbol{B}^{\\mathrm{sk}}``, so
``\\mathrm{tr}\\,\\boldsymbol{B}^{\\mathrm{sk}}`` plays the role of the classical scalar
Skempton coefficient. In the isotropic case it reduces to ``M b / k^{\\mathrm u}``,
equivalently

```math
B = \\frac{1/k^{\\mathrm{hom}} - 1/k_{\\mathrm s}}
          {1/k^{\\mathrm{hom}} - 1/k_{\\mathrm s} + \\varphi\\,(1/k_{\\mathrm f} - 1/k_{\\mathrm s})} .
```

!!! warning "The bound B ≤ 1 does not hold here"
    The familiar ``0 \\le B \\le 1`` assumes a fluid no stiffer than the solid
    grains, ``k_{\\mathrm f} \\le k_{\\mathrm s}``. [`inverse_biot_modulus`](@ref MeanFieldHomogenization.Poromechanics.inverse_biot_modulus) assumes an
    **incompressible** fluid (``k_{\\mathrm f} = \\infty``), so with a compressible solid
    the last term above is negative and ``B > 1``: the pore pressure exceeds the
    applied mean stress, because the pore volume is held fixed while the grains
    themselves compress. This is a genuine consequence of the assumption, not a
    numerical artifact. Strong anisotropy of the pore space, aligned cracks for
    instance, likewise removes any scalar bound.
"""
function skempton_tensor(
        C_hom::TensND.AbstractTens{4}, B::TensND.AbstractTens{2}, M::Number
    )
    return M * (B ⊡ inv(undrained_stiffness(C_hom, B, M)))
end
