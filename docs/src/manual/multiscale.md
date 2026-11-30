# [Multiscale models](@id man-multiscale)

!!! info "Before this page"
    [Homogenization schemes](@ref man-schemes), where the `RVE` and the schemes
    chained below are introduced, and
    [Particle assemblies and N-body schemes](@ref man-assemblies) for the third
    cell type of the table below.

A multiscale model chains homogenizations: the effective property computed at
one scale becomes a phase property at the next. `MeanFieldHomogenization` supports two
ways of writing that chain, and **both are fully supported** — they differ in
what is an object, not in what they compute.

The shape of such a chain, before any code — the four-scale cascade worked out
in [ITZ in concrete](@ref app-itz-concrete). What changes from one scale to the
next is the **morphology**, and therefore the scheme: self-consistent where no
phase surrounds the others, Mori–Tanaka where one does.

```mermaid
%%{init: {"flowchart": {"useMaxWidth": false, "nodeSpacing": 26, "rankSpacing": 34}} }%%
flowchart TB
    S1["hydrate needles + water + air<br/><i>SelfConsistent</i>"]
    HF["ℂ hydrate foam"]
    S2["foam matrix + clinker grains<br/><i>MoriTanaka</i>"]
    CP["ℂ cement paste"]
    S3["paste + extra capillary porosity<br/><i>MoriTanaka</i>"]
    ITZ["ℂ interfacial transition zone"]
    S4["paste matrix + ITZ-coated aggregates<br/><i>MoriTanaka</i>"]
    OUT["ℂ concrete"]

    S1 --> HF --> S2 --> CP --> S3 --> ITZ --> S4 --> OUT
    CP --> S4

    classDef step fill:#eceff1,stroke:#78909c,color:#263238
    classDef state fill:#e3f0fb,stroke:#1565c0,color:#0d3c61
    classDef done fill:#d7f2d7,stroke:#2e7d32,color:#1b5e20
    class S1,S2,S3,S4 step
    class HF,CP,ITZ state
    class OUT done
```

Two features of that chain drive the API below: a scale consumes only the
**effective tensor** of the scales beneath it — the cement paste feeds
*two* consumers — and the scales are otherwise independent, which is exactly what
makes the two writing styles equivalent.

## The cell abstraction

Everything `homogenize` accepts is an
[`AbstractHomogenizationCell`](@ref MeanFieldHomogenization.Core.AbstractHomogenizationCell):

| Cell | Morphology | Schemes |
| :--- | :--- | :--- |
| [`RVE`](@ref) | random, described through the Eshelby auxiliary problem | `Voigt`, `Reuss`, `Dilute`, `DiluteDual`, `MoriTanaka`, `Maxwell`, `PonteCastanedaWillis`, `SelfConsistent`, `AsymmetricSelfConsistent`, `DifferentialScheme` |
| [`Laminate`](@ref) | periodic stack of parallel layers, deterministic | `Laminated` (exact), `Voigt`, `Reuss` |
| [`ParticleAssembly`](@ref) | explicitly located inclusions — positions, not statistics | `ClusterModel`, `EquivalentInclusion`, **plus every `RVE` scheme** |

A scheme that a cell does not serve reports it explicitly rather than
dispatching elsewhere: `MoriTanaka` needs a matrix phase, so it does not apply
to a laminate; `Laminated` needs an ordered stack, so it applies to neither an
RVE nor an assembly; the two N-body schemes need positions, so they do not
apply to an RVE. Any cell can be used at any level of a chain.

The assembly row is the one asymmetry: an assembly is strictly *richer* than an
RVE, so forgetting its positions is always well defined and
[`RVE(asm)`](@ref) does exactly that. Every one-site scheme therefore runs on
an assembly directly — `homogenize(asm, MoriTanaka(), :C)` — which is what
makes "the same microstructure, seen by two families of scheme" a single cell
rather than two. The converse does not exist: an `RVE` has no positions to
invent.

!!! note "Chaining an N-body estimate needs the anisotropic Green operator"
    A cluster or equivalent-inclusion estimate on a cubic array is **cubic, not
    isotropic** — its two shear constants differ. Using one as the *reference*
    of a further N-body scale therefore requires the interaction tensor in an
    anisotropic reference, which is what
    [`green_operator_aniso`](@ref) provides. Nothing extra to write: the
    dispatcher picks it up. It costs milliseconds where the isotropic closed
    form costs microseconds, and `green_nodes` (default 32) tunes its
    quadrature. See [Particle assemblies](@ref man-assemblies).

## Explicit chaining

The direct style: one function per scale, called in order, each handing its
result to the next.

```@example multiscale
using MeanFieldHomogenization, TensND
C_pore, C_hyd, C_clin = iso_stiffness(1.0e-6, 1.0e-6), iso_stiffness(15.0, 10.0), iso_stiffness(100.0, 50.0)

# scale 0 — the hydrate foam
foam = RVE()
add_phase!(foam, :PORE, Ellipsoid(1.0), Dict(:C => C_pore); fraction = :rest)
add_phase!(foam, :hyd, Spheroid(0.02), Dict(:C => C_hyd);
           fraction = 0.7, symmetrize = :iso)
C_foam = homogenize(foam, SelfConsistent(), :C)

# scale 1 — the cement paste, built ON that result
paste = RVE()
add_phase!(paste, :FOAM, Ellipsoid(1.0), Dict(:C => C_foam); fraction = :rest)
add_phase!(paste, :clinker, Ellipsoid(1.0), Dict(:C => C_clin); fraction = 0.2)
C_paste = homogenize(paste, MoriTanaka(), :C)
```

The order of the scales is explicit in the code, and the author controls
exactly what is recomputed. This is the style of most of the
[Applications](@ref app-index) chapters, and it stays the right choice
when a scale needs post-processing before the next one consumes it (a
projection, a strength criterion, a change of variables), or when the
intermediate result is itself the quantity of interest.

## Declarative chaining

The alternative: a property value may **be** another homogenization problem,
wrapped in [`Homogenized`](@ref). The whole multiscale model is then a single
object, and the evaluation order is deduced from the graph rather than
imposed.

```@example multiscale
foam = RVE()
add_phase!(foam, :PORE, Ellipsoid(1.0), Dict(:C => C_pore); fraction = :rest)
add_phase!(foam, :hyd, Spheroid(0.02), Dict(:C => C_hyd);
           fraction = 0.7, symmetrize = :iso)

paste = RVE()
add_phase!(paste, :FOAM, Ellipsoid(1.0), Dict(:C => Homogenized(foam, SelfConsistent())); fraction = :rest)   # ← the nested homogenization
add_phase!(paste, :clinker, Ellipsoid(1.0), Dict(:C => C_clin); fraction = 0.2)

C_nested = homogenize(paste, MoriTanaka(), :C)   # resolves `foam` on the way
C_nested == C_paste                              # the explicit chain, to the last bit
```


### What the declarative form provides

**One object per model.** The chain can be stored, passed around, compared and
parameterized as a whole, instead of living in the control flow of a script.

**Sensitivities across every scale, without bookkeeping.**
[`NestedParameter`](@ref) addresses a scalar *inside* a nested cell, so
`derivative` / `gradient` / `jacobian` cross the whole chain in a single
`ForwardDiff` pass:

```@example multiscale
p = nested(:FOAM, :C, property(:hyd, :C, :shear))   # μ of the hydrates, two scales down
gradient(paste, MoriTanaka(), [p]; indexer = C -> k_mu(C)[2])
```

Written explicitly, the same derivative needs a hand-rolled closure over every
scale and, if the scales are to be differentiated jointly, explicit
`ForwardDiff.Tag` handling, as in the explicit style of
[Quasi-brittle strength](@ref app-strength).

**One inner cell, several properties.** `Homogenized(cell, scheme)` with no
`property` **inherits the key it is stored under**: the same object answers
`:C` with the inner effective stiffness and `:K` with the inner effective
conductivity. A coupled elastic/diffusion model therefore describes its
microstructure once instead of twice.

```@example multiscale
foam_CK = RVE()
add_phase!(foam_CK, :PORE, Ellipsoid(1.0), Dict(:C => C_pore, :K => TensISO{3}(1.0)); fraction = :rest)
add_phase!(foam_CK, :hyd, Spheroid(0.02), Dict(:C => C_hyd, :K => TensISO{3}(0.01));
           fraction = 0.7, symmetrize = :iso)
h = Homogenized(foam_CK, SelfConsistent())
paste_CK = RVE()
add_phase!(paste_CK, :FOAM, Ellipsoid(1.0), Dict(:C => h, :K => h); fraction = :rest)
add_phase!(paste_CK, :clinker, Ellipsoid(1.0), Dict(:C => C_clin, :K => TensISO{3}(0.01)); fraction = 0.2)
k_mu(homogenize(paste_CK, MoriTanaka(), :C)), canonical_components(homogenize(paste_CK, MoriTanaka(), :K))[1, 1]
```

### Cost, and the memoization

Within one `homogenize` call, each `(Homogenized, key)` pair is evaluated
**exactly once**, however many times a scheme reads the property. This matters
for the iterative schemes: `SelfConsistent` reads the phase properties once
per iteration, so without memoization a nested cell would be re-homogenized a
hundred times.

The cache is task-local and torn down when the call returns. Nothing is shared
between two evaluations — which is what keeps two nested `derivative` calls,
with different `ForwardDiff` tags, from ever seeing each other's values. When
no property is a `Homogenized`, the resolution is the identity and costs
nothing.

Cells nested more than `MeanFieldHomogenization.Core.MAX_NESTING` deep raise, rather than
looping: the usual cause is a cell nested inside itself.

## Choosing between the two

| | explicit | declarative |
| :--- | :--- | :--- |
| construction | one call per scale, in order | one object; order deduced |
| what is an object | each scale's *result* | the *model* |
| sensitivities | manual closure over the chain | `nested(...)` lens |
| several properties | one call per property per scale | one nested cell answers all keys |
| intermediate results | directly available | recomputed unless you ask for them |
| post-processing between scales | natural | do it explicitly instead |
| aging viscoelasticity | supported | supported for an `RVE` or a `Laminate` (see below) |

Neither is deprecated. Use the explicit style when the scales need individual
attention, the declarative one when the model is the object of interest —
typically when it is to be differentiated, fitted or swept.

## [Limitations](@id man-multiscale-limitations)

- **Aging viscoelasticity.** Inside [`homogenize_alv`](@ref), a `Homogenized`
  phase is homogenized in aging viscoelasticity on the time grid of the
  enclosing call, once for the whole call: the result is that of the explicit
  two-step chain ([Homogenizing](@ref man-visco-homogenizing) shows both). The
  nested cell must be one the aging calculation covers, an `RVE` with its schemes
  or a `Laminate` with `Laminated`, `Voigt` or `Reuss`. A
  [`ParticleAssembly`](@ref) is refused with an `ArgumentError`, directly or
  nested: its two N-body schemes have no aging counterpart. An elastic assembly
  can be homogenized first, with [`homogenize`](@ref), and its tensor given as
  the property.
- The declarative form does not check scale separation. That remains the
  modeler's responsibility, exactly as in the explicit form.

## Writing a new cell type

A new cell subtypes
[`AbstractHomogenizationCell`](@ref MeanFieldHomogenization.Core.AbstractHomogenizationCell)
and provides:

- `validate_cell(cell)` — the structural check `homogenize` runs first;
- one `_evaluate(cell, scheme::HomogenizationScheme, ::Val{property}; kw...)`
  per supported scheme (type the scheme argument: leaving it untyped is
  ambiguous with the error-raising fallback);
- `cell_member_names`, `cell_container_property` and `cell_set_property` to
  take part in declarative nesting and in the parameter lenses; optionally
  `cell_has_property`, whose default asks `cell_container_property` and reads
  an `ArgumentError` or a `KeyError` as "absent".

`RVE` and `Laminate` are the two worked examples.

## Where to go next

[Laminates](@ref man-laminates) describes the second cell of the table above, a
periodic stack solved exactly rather than estimated. The tutorial
[Multiscale chaining: explicit and declarative, side by side](@ref tut-laminate-multiscale)
writes one chain in both styles, and
[The interfacial transition zone in concrete](@ref app-itz-concrete) carries the
four-scale cascade drawn above through to the concrete.

Next in this chapter: [Particle assemblies and N-body schemes](@ref man-assemblies) — cells that carry the positions of their particles, for the schemes that resolve the interactions.
