# =============================================================================
#  density_tensors.jl — the second- and fourth-rank crack density tensors of a
#  set of crack families, and the dilute compliance they give for circular
#  cracks in an isotropic matrix.
#
#  For families of densities ε_i and normals n_i (ε = N a³ for circular cracks
#  of radius a, the density of the package),
#
#      α = Σ_i ε_i n_i ⊗ n_i ,        β = Σ_i ε_i n_i ⊗ n_i ⊗ n_i ⊗ n_i ,
#
#  and the compliance contribution of circular cracks in an isotropic matrix
#  (theory/cod_tensors.md, the penny crack) is linear in n ⊗ n and in
#  n ⊗ n ⊗ n ⊗ n: summed without interaction, it depends on the orientations
#  through α and β only. That is what makes them the variables of a crack
#  orientation distribution (theory/cross_property.md).
# =============================================================================

"""
    crack_density_tensors(families) -> (; α, β)

Second- and fourth-rank crack density tensors
``\\boldsymbol\\alpha = \\sum_i\\varepsilon_i\\,\\underline n_i\\otimes\\underline n_i`` and
``\\mathbb\\beta = \\sum_i\\varepsilon_i\\,\\underline n_i\\otimes\\underline n_i\\otimes\\underline n_i\\otimes\\underline n_i``
of crack families given as pairs `(ε, crack)`, `ε` the density of the package
(``N a^3`` for circular cracks) and `crack` any crack, of which only the normal
is read. Both are returned in the canonical basis.

An `RVE` gives its crack phases in the same way:
`crack_density_tensors(rve)`.
"""
function crack_density_tensors(families)
    isempty(families) && throw(ArgumentError("crack_density_tensors: no crack family"))
    terms = [(ε, TensND.express(crack_normal(crack), TensND.CanonicalBasis{3, eltype(crack_normal(crack))}())) for (ε, crack) in families]
    α = sum(ε * (n ⊗ n) for (ε, n) in terms)
    β = sum(ε * (n ⊗ n ⊗ n ⊗ n) for (ε, n) in terms)
    return (; α, β)
end

"""
    dilute_crack_compliance(α, β, C₀) -> 𝕊

Compliance added by circular cracks of density tensors `α` and `β`
([`crack_density_tensors`](@ref)) to an isotropic matrix of stiffness `C₀`,
without interaction, that is in the non-interaction approximation of Kachanov, the
[`DiluteDual`](@ref MeanFieldHomogenization.Schemes.DiluteDual) estimate:

```math
\\Delta\\mathbb S = h\\Bigl[\\tfrac12\\bigl(\\boldsymbol 1\\stackrel{s}{\\boxtimes}\\boldsymbol\\alpha
  + \\boldsymbol\\alpha\\stackrel{s}{\\boxtimes}\\boldsymbol 1\\bigr) - \\frac{\\nu_0}{2}\\,\\mathbb\\beta\\Bigr],
\\qquad h = \\frac{32\\,(1-\\nu_0^2)}{3\\,(2-\\nu_0)\\,E_0},
```

``(\\boldsymbol a\\stackrel{s}{\\boxtimes}\\boldsymbol b)_{ijkl} = (a_{ik}b_{jl}+a_{il}b_{jk})/2``. It is the sum
of the compliance contributions of the families, written with the moments of
the orientations only.
"""
function dilute_crack_compliance(α::TensND.AbstractTens{2, 3}, β::TensND.AbstractTens{4, 3}, C₀::TensND.TensISO{4, 3})
    E₀, ν₀ = TensND.E_nu(C₀)
    h = 32 * (1 - ν₀^2) / (3 * (2 - ν₀) * E₀)
    𝟏 = TensND.tens_Id2(3, eltype(α))
    return h * ((𝟏 ⊠ˢ α + α ⊠ˢ 𝟏) / 2 - (ν₀ / 2) * β)
end
