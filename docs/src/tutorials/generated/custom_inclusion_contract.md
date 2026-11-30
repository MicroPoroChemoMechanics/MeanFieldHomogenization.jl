```@meta
EditURL = "../../../../scripts/80_custom_inclusion_contract.jl"
```

# [The custom-inclusion interface: three entry levels, one answer](@id tut-custom-inclusion-contract)

!!! tip "The whole page as one script"
    Every block of this page, in order, is [`scripts/80_custom_inclusion_contract.jl`](https://github.com/MicroPoroChemoMechanics/MeanFieldHomogenization.jl/blob/main/scripts/80_custom_inclusion_contract.jl).
    From a clone of the repository, `julia --project=docs -e 'using Pkg; Pkg.instantiate()'`
    once, then `julia scripts/80_custom_inclusion_contract.jl`, runs it end to end.

!!! info "Before this page"
    The tutorial [Hill polarization tensors in practice](@ref tut-hill-tensors),
    whose Hill tensor is the first of the three entry levels, and the theory
    page [Concentration and contribution tensors](@ref th-concentration), which
    derives every tensor of the interface from that one.

`MeanFieldHomogenization` lets an arbitrary morphology take part in every homogenization
scheme, in elasticity and in transport, without touching the package. This is
the counterpart of the `user_inclusion` mechanism of the C++/Python `echoes`
codebase, but leveled: you implement the **lowest level you can reach** and
the package derives everything above it.

| Level | You supply | You get |
|---|---|---|
| **A** | the Hill tensor ``\mathbb P`` | the 8 concentration tensors, the 4 contribution tensors, every scheme |
| **B** | the concentration tensor ``\mathbb A`` (both sides of it if the inclusion is heterogeneous) | the derived concentrations, the contributions, every scheme |
| **C** | the contribution tensors ``\mathbb N``, ``\mathbb H`` | the contribution-based schemes |

This script drives the same physical inclusion through all three levels and
checks that the schemes cannot tell them apart. The point is not the numbers
— they are identical by construction — but that *the bookkeeping is identical*.

See the manual page [Custom inclusions](@ref man-custom-inclusions) and the
developer page [Adding a new inclusion](@ref dev-adding-inclusion) for the full
requirements.

````@example custom_inclusion_contract
using MeanFieldHomogenization
using TensND
using Printf
using LinearAlgebra
````

## The reference: a tilted prolate spheroid

Tilted, so that the effective tensor is anisotropic and a dropped
rotation cannot hide behind an isotropic answer.

````@example custom_inclusion_contract
C₀ = TensISO{3}(3 * 30.0, 2 * 10.0)      # matrix
C₁ = TensISO{3}(3 * 60.0, 2 * 20.0)      # inclusion
K₀ = TensISO{3}(2.0)                     # matrix conductivity
K₁ = TensISO{3}(7.0)

ell = Ellipsoid(3.0, 1.0, 1.0; euler_angles = (0.3, 0.7, 0.0))
semi = (3.0, 1.0, 1.0)
basis = MeanFieldHomogenization.inclusion_basis(ell)
````

## Level A — the Hill tensor

One callback. Everything else is derived: the eight concentration tensors, the
four contribution tensors, and every scheme.

````@example custom_inclusion_contract
level_A = CustomInclusion(
    semi; basis,
    hill_tensor = (P₀; kw...) -> hill_tensor(ell, P₀; kw...),
)
````

`P₀` is a 4th-order stiffness in elasticity and a 2nd-order conductivity in
transport, so a single callback serves both physics.

## Level B — the concentration tensor

For a morphology whose ``\mathbb P`` has no convenient closed form, or when
an external solver returns ``\mathbb A`` directly.

The inclusion here is **homogeneous**, so the strain-side tensor alone is
enough: the stress side follows from
``\mathbb A_{\sigma\varepsilon} = \mathbb C_1:\mathbb A_{\varepsilon\varepsilon}``.
A heterogeneous inclusion has no such ``\mathbb C_1`` and must supply
`flux_gradient_concentration` as well, as `LayeredSphere` does. Omitting it is
silent: `Dilute` and `MoriTanaka` stay right, only the self-consistent schemes
drift. As for level A, each callback serves both physics.

````@example custom_inclusion_contract
level_B = CustomInclusion(
    semi; basis,
    gradient_gradient_concentration = (P₁, P₀; kw...) -> gradient_gradient_concentration(ell, P₁, P₀; kw...),
)
````

## Level C — the contribution tensors

The last resort, and the one that gives the least: contribution tensors alone
do not determine the dilute concentration tensor ``\mathbb A``, so
Mori–Tanaka and the self-consistent schemes stay out of reach.

````@example custom_inclusion_contract
level_C = CustomInclusion(
    semi; basis,
    property_contribution = (P₁, P₀; kw...) -> property_contribution(ell, P₁, P₀; kw...),
    inverse_property_contribution = (P₁, P₀; kw...) -> inverse_property_contribution(ell, P₁, P₀; kw...),
)
````

## Checking conformance before use

`check_inclusion_interface` reports the level-0 methods, the level it found,
and — this is the useful part — what that level leaves unavailable.

````@example custom_inclusion_contract
println("="^78)
check_inclusion_interface(level_A)
println()
check_inclusion_interface(level_C)
println("="^78)
````

## The schemes cannot tell them apart

````@example custom_inclusion_contract
function rve_with(geom, prop_m, prop_i, key)
    r = RVE(; distribution_shape = Ellipsoid(1.0))
    add_phase!(r, :M, Ellipsoid(1.0), Dict(key => prop_m); fraction = :rest)
    add_phase!(r, :I, geom, Dict(key => prop_i); fraction = 0.25)
    return r
end

c1111(C) = canonical_components(C)[1, 1, 1, 1]
k11(K) = canonical_components(K)[1, 1]

ALL = (
    "Dilute" => Dilute(), "DiluteDual" => DiluteDual(),
    "MoriTanaka" => MoriTanaka(), "Maxwell" => Maxwell(),
    "PCW" => PonteCastanedaWillis(), "SelfConsistent" => SelfConsistent(),
    "ASC" => AsymmetricSelfConsistent(), "Differential" => DifferentialScheme(),
)
LEVEL_C_OK = ("Dilute", "DiluteDual", "Maxwell", "PCW", "Differential")

println("\nElasticity — C_eff[1,1,1,1]\n", "-"^78)
@printf "%-16s %14s %14s %14s %14s\n" "scheme" "Ellipsoid" "level A" "level B" "level C"
for (name, sch) in ALL
    ref = c1111(homogenize(rve_with(ell, C₀, C₁, :C), sch, :C))
    vA = c1111(homogenize(rve_with(level_A, C₀, C₁, :C), sch, :C))
    vB = c1111(homogenize(rve_with(level_B, C₀, C₁, :C), sch, :C))
    if name in LEVEL_C_OK
        vC = c1111(homogenize(rve_with(level_C, C₀, C₁, :C), sch, :C))
        @printf "%-16s %14.8f %14.8f %14.8f %14.8f\n" name ref vA vB vC
    else
        @printf "%-16s %14.8f %14.8f %14.8f %14s\n" name ref vA vB "n/a"
    end
end

println("\nConduction — K_eff[1,1]\n", "-"^78)
@printf "%-16s %14s %14s %14s %14s\n" "scheme" "Ellipsoid" "level A" "level B" "level C"
for (name, sch) in (
        "Dilute" => Dilute(), "DiluteDual" => DiluteDual(),
        "MoriTanaka" => MoriTanaka(), "Maxwell" => Maxwell(),
    )
    ref = k11(homogenize(rve_with(ell, K₀, K₁, :K), sch, :K))
    vA = k11(homogenize(rve_with(level_A, K₀, K₁, :K), sch, :K))
    vB = k11(homogenize(rve_with(level_B, K₀, K₁, :K), sch, :K))
    if name in LEVEL_C_OK
        vC = k11(homogenize(rve_with(level_C, K₀, K₁, :K), sch, :K))
        @printf "%-16s %14.8f %14.8f %14.8f %14.8f\n" name ref vA vB vC
    else
        @printf "%-16s %14.8f %14.8f %14.8f %14s\n" name ref vA vB "n/a"
    end
end
````

Every column agrees to the last digit: the levels are algebraically equivalent
reformulations of the same information, and the schemes consume whichever is
available.

## Level 2 — the amount × contribution mechanism

A scheme adds up **an amount times a size-independent contribution**. For a
volume fraction that is simply ``f\,\mathbb N``, and there is nothing to
implement. For a *flat* object measured by a **density** the prefactor is
geometric — ``4\pi/3`` for an elliptical crack of Budiansky density
``\varepsilon^{3\mathrm d} = N a b^2`` — and that is exactly the mechanism
`density_factor` fills.

````@example custom_inclusion_contract
crack = EllipticCrack(1.0, 0.25)
flat = CustomInclusion(
    (1.0, 0.25, 0.0);
    basis = MeanFieldHomogenization.inclusion_basis(crack),
    density_factor = 4π / 3,
    inverse_property_contribution = (P₀; kw...) -> inverse_property_contribution(crack, P₀; kw...),
    property_contribution = (P₀; kw...) -> property_contribution(crack, P₀; kw...),
)

function cracked(geom, ε)
    r = RVE(; distribution_shape = Ellipsoid(1.0))
    add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => C₀); fraction = :rest)
    add_phase!(r, :cr, geom, Dict(:C => C₀); density = ε)
    return r
end

println("\nFlat object with a density amount — C_eff[1,1,1,1]\n", "-"^78)
@printf "%-8s %18s %18s\n" "ε" "EllipticCrack" "CustomInclusion"
for ε in (0.0, 0.02, 0.05, 0.1)
    @printf "%-8.2f %18.10f %18.10f\n" ε c1111(homogenize(cracked(crack, ε), MoriTanaka(), :C)) c1111(homogenize(cracked(flat, ε), MoriTanaka(), :C))
end
````

## What is free: orientation averaging

`IsoSymmetrize` / `TISymmetrize` are applied by the *scheme*, after the
callback returns — so a custom inclusion inherits them at no cost. The only
obligations are to return tensors in the **global** frame, and to know that
under symmetrization the scheme hands the kernel a pre-projected reference
medium (isotropic by default).

````@example custom_inclusion_contract
function oriented(geom_at, nbins, f)
    r = RVE(; distribution_shape = Ellipsoid(1.0))
    add_phase!(r, :M, Ellipsoid(1.0), Dict(:C => C₀); fraction = :rest)
    for (i, bin) in enumerate(polar_orientation_bins(nbins))
        add_phase!(
            r, Symbol(:I, i), geom_at(bin.θ), Dict(:C => C₁);
            fraction = f * bin.weight, symmetrize = TISymmetrize((0.0, 0.0, 1.0))
        )
    end
    return r
end

spheroid_at(θ) = Ellipsoid(3.0, 1.0, 1.0; euler_angles = (θ, 0.0, 0.0))
custom_at(θ) = let e = spheroid_at(θ)
    CustomInclusion(
        semi; basis = MeanFieldHomogenization.inclusion_basis(e),
        hill_tensor = (P₀; kw...) -> hill_tensor(e, P₀; kw...)
    )
end

C_ref = homogenize(oriented(spheroid_at, 12, 0.2), MoriTanaka(), :C)
C_cus = homogenize(oriented(custom_at, 12, 0.2), MoriTanaka(), :C)

println("\nOrientation distribution (12 polar bins) + TISymmetrize\n", "-"^78)
println(
    "  native  : ", typeof(C_ref).name.name, "   C₃₃₃₃ = ",
    round(canonical_components(C_ref)[3, 3, 3, 3], digits = 10)
)
println(
    "  custom  : ", typeof(C_cus).name.name, "   C₃₃₃₃ = ",
    round(canonical_components(C_cus)[3, 3, 3, 3], digits = 10)
)
@printf "  ‖Δ‖ = %.3e\n" norm(C_cus - C_ref)
````

The exact transverse-isotropic average is applied identically in both cases:
the custom inclusion never had to know that orientation averaging existed.

## Where to go next

The callbacks above return closed-form tensors, but the interface only asks for
tensors. [An inclusion whose response is a neural network](@ref tut-neural-inclusion)
supplies them from a trained surrogate, through levels A and B, and examines
what stays exact whatever the quality of the fit. Morphologies solved by
finite elements enter through the same levels, as described in
[Finite-element inclusions](@ref man-fe-inclusions).

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

