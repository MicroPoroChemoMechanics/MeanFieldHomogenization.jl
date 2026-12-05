# =============================================================================
#  green_dipole.jl
#
#  Real-space gradient of the elastic Green function of an *isotropic*
#  infinite matrix (Kelvin / Lord Kelvin 1848), and the displacement field it
#  generates when contracted with a polarization (force-dipole) tensor.
#
#  Unlike the Fourier-space Green operator used by the Hill-tensor kernels,
#  this is the point-source solution in physical space.  Its role is to
#  provide the far field of a bounded heterogeneity, which is what makes a
#  *finite* numerical Eshelby cell behave like an infinite medium: imposing
#
#       u(x) = E·x + ∇G(x) : Π            on the outer boundary
#
#  instead of the plain Hashin condition `u = E·x` removes the leading
#  O((a/R)³) bias of the truncation.  See Adessina, Barthélémy, Lavergne &
#  Ben Fraj, *Int. J. Eng. Sci.* 119 (2017) 1-15.
#
#  The anisotropic counterpart (Pan-Chou closed form for transverse isotropy,
#  or the Barnett-Willis line integral in general) is not implemented.
# =============================================================================

"""
    green_gradient_iso(C₀::TensISO{4,3}, x) -> SArray{Tuple{3,3,3}}

Gradient ``\\partial G_{ij}/\\partial x_k`` of the Kelvin Green function of an
isotropic elastic matrix `C₀`, evaluated at ``\\underline{x} \\ne \\underline{0}``.

With ``r = \\|\\underline{x}\\|``, ``\\underline{n} = \\underline{x}/r`` and
``A = 1/\\bigl(16\\pi\\mu(1-\\nu)\\bigr)`` the Kelvin solution reads

```math
G_{ij}(\\underline{x}) = \\frac{A}{r}\\left[(3-4\\nu)\\,\\delta_{ij} + n_i n_j\\right],
```

so that

```math
\\frac{\\partial G_{ij}}{\\partial x_k}
  = \\frac{A}{r^{2}}\\left[-(3-4\\nu)\\,\\delta_{ij} n_k
      + \\delta_{ik} n_j + \\delta_{jk} n_i - 3\\,n_i n_j n_k\\right].
```

Returned as a static `3×3×3` array indexed `[i, j, k]`.

Throws a `DomainError` at the origin.  Type-generic (`Float64`,
`ForwardDiff.Dual`, symbolic scalars).

See also [`dipole_displacement_iso`](@ref).
"""
function green_gradient_iso(C₀::TensND.TensISO{4, 3}, x::AbstractVector)
    μ, ν = TensND.mu_nu(C₀)
    return _green_gradient_iso(μ, ν, x)
end

function _green_gradient_iso(μ, ν, x::AbstractVector)
    r = sqrt(x[1]^2 + x[2]^2 + x[3]^2)
    iszero(r) && throw(
        DomainError(
            x, "the Kelvin Green function is singular at the origin"
        )
    )
    n = SVector{3}(x[1] / r, x[2] / r, x[3] / r)
    A = one(r) / (16 * π * μ * (1 - ν) * r^2)
    c = 3 - 4 * ν
    δ = (i, j) -> _δ(i, j, typeof(A))
    # A comprehension, kept on measurement: the same 27 entries by `_sfill`
    # allocate nothing but take 1.4 times as long.
    return SArray{Tuple{3, 3, 3}}(
        @inbounds [
            A * (
                -c * δ(i, j) * n[k] + δ(i, k) * n[j] + δ(j, k) * n[i] -
                    3 * n[i] * n[j] * n[k]
            )
                for i in 1:3, j in 1:3, k in 1:3
        ]
    )
end

"""
    dipole_displacement_iso(C₀::TensISO{4,3}, x, Π) -> SVector{3}

Displacement field at `x` generated in an infinite isotropic matrix `C₀` by a
point **polarization** (force dipole) `Π`, i.e. the contraction

```math
u_i(\\underline{x}) = \\frac{\\partial G_{ij}}{\\partial x_k}(\\underline{x})\\; \\Pi_{jk}.
```

`Π` has the dimension of a stress times a volume: for an inclusion of volume
``V_{\\mathcal{I}}`` carrying a uniform polarization ``\\boldsymbol{\\pi}`` (i.e.
``\\boldsymbol{\\sigma} = \\mathbb{C}_0:\\boldsymbol{\\varepsilon} + \\boldsymbol{\\pi}`` inside it),
``\\boldsymbol{\\Pi} = V_{\\mathcal{I}}\\,\\boldsymbol{\\pi}``.

For a symmetric `Π` the closed form collapses to

```math
\\underline{u}(\\underline{x}) = \\frac{1}{16\\pi\\mu(1-\\nu)r^{2}}
   \\Bigl[-2(1-2\\nu)\\,\\boldsymbol{\\Pi}\\cdot\\underline{n}
          + \\mathrm{tr}(\\boldsymbol{\\Pi})\\,\\underline{n}
          - 3(\\underline{n}\\cdot\\boldsymbol{\\Pi}\\cdot\\underline{n})\\,\\underline{n}\\Bigr],
```

which is the form evaluated here — it costs one matrix-vector product instead
of building the full `3×3×3` gradient, and is the expression used for the
corrected boundary condition of a finite Eshelby cell.

`Π` may be given as a `3×3` matrix or as a `TensND` 2nd-order tensor; in the
latter case it is read in the canonical frame.

See also [`green_gradient_iso`](@ref).
"""
function dipole_displacement_iso(C₀::TensND.TensISO{4, 3}, x::AbstractVector, Π)
    μ, ν = TensND.mu_nu(C₀)
    return _dipole_displacement_iso(μ, ν, x, _as_matrix3(Π))
end

function _dipole_displacement_iso(μ, ν, x::AbstractVector, P::AbstractMatrix)
    r = sqrt(x[1]^2 + x[2]^2 + x[3]^2)
    iszero(r) && throw(
        DomainError(
            x, "the Kelvin Green function is singular at the origin"
        )
    )
    n = SVector{3}(x[1] / r, x[2] / r, x[3] / r)
    A = one(r) / (16 * π * μ * (1 - ν) * r^2)
    Pn = SVector{3}(
        P[1, 1] * n[1] + P[1, 2] * n[2] + P[1, 3] * n[3],
        P[2, 1] * n[1] + P[2, 2] * n[2] + P[2, 3] * n[3],
        P[3, 1] * n[1] + P[3, 2] * n[2] + P[3, 3] * n[3],
    )
    trP = P[1, 1] + P[2, 2] + P[3, 3]
    nPn = Pn[1] * n[1] + Pn[2] * n[2] + Pn[3] * n[3]
    a = -2 * (1 - 2 * ν)
    return A * (a * Pn + (trP - 3 * nPn) * n)
end

_as_matrix3(P::AbstractMatrix) = P
_as_matrix3(P::TensND.AbstractTens{2, 3}) = TensND.canonical_components(P)

# ─── The transport counterpart ───────────────────────────────────────────────
#
#  The same construction one tensor order down, for the scalar conduction
#  problem: `G = 1/(4πk₀r)` in place of the Kelvin solution, a vector moment in
#  place of a tensor one, and a temperature in place of a displacement.  It is
#  what makes a finite conduction cell behave like an infinite medium, and it is
#  needed by any non-ellipsoidal morphology solved in transport.

"""
    green_gradient_iso2(K₀::TensISO{2,3}, x) -> SVector{3}
    green_gradient_iso2(k₀::Number, x) -> SVector{3}

Gradient ``\\partial G/\\partial x_k`` of the Green function of an isotropic
conducting matrix of conductivity ``k_0``, evaluated at ``\\underline{x} \\ne \\underline{0}``.

With ``r = \\|\\underline{x}\\|``,

```math
G(\\underline{x}) = \\frac{1}{4\\pi k_0 r},
\\qquad
\\frac{\\partial G}{\\partial x_k} = -\\frac{x_k}{4\\pi k_0 r^3} .
```

Throws a `DomainError` at the origin. Type-generic.

See also [`dipole_temperature_iso`](@ref), and
[`green_gradient_iso`](@ref) for the elastic case this mirrors.
"""
green_gradient_iso2(K₀::TensND.TensISO{2, 3}, x::AbstractVector) =
    green_gradient_iso2(first(TensND.coefficients(K₀)), x)

function green_gradient_iso2(k₀::Number, x::AbstractVector)
    r2 = x[1]^2 + x[2]^2 + x[3]^2
    iszero(r2) && throw(
        DomainError(x, "the conduction Green function is singular at the origin")
    )
    c = -inv(4 * π * k₀ * r2 * sqrt(r2))
    return SVector{3}(c * x[1], c * x[2], c * x[3])
end

"""
    dipole_temperature_iso(K₀, x, M) -> Number

Temperature at `x` radiated in an infinite isotropic conducting matrix by a
point **polarization** of vector moment `M`,

```math
T(\\underline{x}) = \\frac{\\partial G}{\\partial x_k}(\\underline{x})\\, M_k
     = -\\frac{\\underline{M}\\cdot\\underline{x}}{4\\pi k_0 r^3} .
```

`M` has the dimension of a flux times a volume: an inclusion of volume
``V_{\\mathcal{I}}`` carrying a uniform polarization ``\\underline{\\pi}`` (that is,
``\\underline{q} = -\\boldsymbol{K}_0\\cdot\\underline{\\operatorname{grad}}\\,T + \\underline{\\pi}`` inside
it) radiates with ``\\underline{M} = V_{\\mathcal{I}}\\,\\underline{\\pi}``.

**On the sign.** It is the one that follows from the two definitions above, and
it is worth measuring rather than trusting: a wrong sign leaves the *corrected*
answer carrying exactly **twice** the truncation bias instead of none, which
looks like a mesh that will not converge rather than like an algebra mistake.
The factor of two is the signature, and it is what a test should flip on
purpose to see.

See also [`dipole_displacement_iso`](@ref).
"""
function dipole_temperature_iso(K₀, x::AbstractVector, M)
    dG = green_gradient_iso2(K₀, x)
    return dG[1] * M[1] + dG[2] * M[2] + dG[3] * M[3]
end
