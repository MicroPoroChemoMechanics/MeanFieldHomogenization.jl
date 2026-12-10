# [Homogenization schemes](@id man-schemes)

!!! info "Before this page"
    The theory page [Homogenization schemes](@ref th-homogenization), where each
    estimate called below is derived, and, for a first reading,
    [Getting started](@ref getting-started), which builds a first RVE.

The `MeanFieldHomogenization.Schemes` module provides ten classical mean-field
homogenization schemes plus a [`RVE`](@ref) container holding the phases with
their geometries, properties and volume fractions or crack densities.

## Building an RVE

An `RVE` is the morphological picture, written down: phases, each with a
geometry, properties and an amount. **No phase is singled out.** Whether one of
them acts as a matrix is not a property of the microstructure but of the model
applied to it, and it is stated on the scheme — see
[Who is the matrix?](@ref man-who-is-the-matrix) below. The drawings of this
page are redrawn after the Echoes book [echoes](@cite), and every scheme is drawn
on its own theory page, listed in [The schemes at a glance](@ref th-schemes-glance).

![Matrix carrying ellipsoids and coated spheres — the morphology Mori–Tanaka reads into an RVE](../assets/schemes/rve_mori_tanaka.svg)

```@example schemes
using MeanFieldHomogenization, TensND

rve = RVE()
add_phase!(rve, :M, Sphere(),
           Dict(:C => iso_stiffness(10.0, 5.0)); fraction = :rest)
add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 0.5),
           Dict(:C => iso_stiffness(20.0, 10.0)); fraction = 0.2)
add_phase!(rve, :CRACK, PennyCrack(1.0),
           Dict(:C => iso_stiffness(10.0, 5.0)); density  = 0.05)
nothing #hide
```

`fraction = :rest` declares the phase that takes up the volume the others
leave, `1 - Σ f`. It is pure bookkeeping — it says nothing about morphology —
and an RVE may equally well have none, with every fraction given explicitly.

Volume fractions are stored at the RVE level (not on the inclusions), so a
single inclusion remains usable for concentration-tensor calculations without
any RVE machinery ([`hill_tensor`](@ref), [`gradient_gradient_concentration`](@ref), …).
Crack densities are excluded from the unit sum: a flat crack's volume vanishes
in the penny limit while its density stays finite.

### [Who is the matrix?](@id man-who-is-the-matrix)

Three independent things go under the name "matrix". They are stated
separately.

**The phase that takes up the complement** is bookkeeping, declared on the
phase with `fraction = :rest`. Which fractions are given and which is derived
is governed by the RVE's [`AbstractFractionClosure`](@ref):

```@example schemes
RVE()                       # inferred: ComplementFraction() if a phase says
                            # `fraction = :rest`, StrictFractions() otherwise
RVE(; closure = :strict)    # the declared fractions must already sum to 1
RVE(; closure = :rescale)   # they are relative proportions: 2, 3, 5 → 0.2, 0.3, 0.5
```

**The reference medium** — the infinite medium each inclusion is embedded in —
is a modeling choice, and belongs to the scheme:

```@example schemes
homogenize(rve, MoriTanaka(:M), :C)   # :M is the reference medium
homogenize(rve, MoriTanaka(:I), :C)   # so is :I — a different composite
homogenize(rve, MoriTanaka(), :C)     # unnamed: the `:rest` phase, if there is one
```

Naming nothing works only when the RVE designates a complement phase; otherwise
the scheme errors and lists the candidates, because guessing would silently
return a different composite. Which schemes need one:

| Needs a reference medium | Does not |
| --- | --- |
| `Dilute`, `DiluteDual`, `MoriTanaka`, `Maxwell`, `PonteCastanedaWillis`, `DifferentialScheme`, `AsymmetricSelfConsistent` | `Voigt`, `Reuss`, `SelfConsistent`, `Laminated` |

**The homogeneous solid** of microporomechanics is a third notion again, and
[`biot_tensor`](@ref) / [`poroelastic_parameters`](@ref) take it as `solid =`.

!!! note "A `ParticleAssembly` does keep a matrix"
    [`add_matrix!`](@ref) still exists, on
    [`ParticleAssembly`](@ref MeanFieldHomogenization.Assemblies.ParticleAssembly)
    only. There it is structural rather than a modeling choice: both N-body
    models are written against a reference medium the particles sit in.

## Calling a scheme

```@example schemes
C_voigt = homogenize(rve, Voigt())         # type-instance
C_mt    = homogenize(rve, :mt)             # Symbol shortcut (lowercase canonical)
C_sc    = homogenize(rve, SelfConsistent(; abstol = 1e-12, maxiters = 200))
```

Every scheme takes the optional kwarg `property = :C` (default,
elasticity) or `property = :K` (conductivity). Iterative schemes also
accept `abstol`, `reltol`, `maxiters`, `damping`, `verbose` and
`select_best` — see [Solver tolerances](@ref man-schemes-tolerances) for what
they mean and, in particular, for why `reltol` is usually the one that
decides when the iteration stops.

| Long form | Short / ECHOES code |
| :-- | :-- |
| `:voigt` | `:v`, `:V`, `:Voigt`, `:VOIGT` |
| `:reuss` | `:r`, `:R` … |
| `:dilute` | `:dil`, `:DIL` |
| `:dilute_dual` | `:dild`, `:DILD` |
| `:mori_tanaka` | `:mt`, `:MT` |
| `:maxwell` | `:max`, `:MAX` |
| `:ponte_castaneda_willis` | `:pcw`, `:PCW` |
| `:self_consistent` | `:sc`, `:SC` |
| `:asymmetric_self_consistent` | `:asc`, `:ASC` |
| `:differential` | `:diff`, `:DIFF` |
| `:cluster` | `:cluster_model`, `:ClusterModel`, `:CLUSTER` |
| `:mem` | `:MEM`, `:multipole_expansion`, `:MultipoleExpansion` |
| `:eim` | `:EIM`, `:equivalent_inclusion` |

!!! note "The last three act on a different cell"
    `:cluster`, `:mem` and `:eim` are **N-body** schemes: they resolve the interaction
    between individual inclusions and therefore need their positions, which an
    `RVE` does not carry. They act on a [`ParticleAssembly`](@ref) instead — see
    [the particle-assembly page](@ref man-assemblies).

### [The raw Mori–Tanaka estimate](@id man-schemes-raw-mt)

With inclusion families of different shapes or orientations,
the Mori–Tanaka estimate has no major symmetry ([theory](@ref th-scheme-mori-tanaka)).
`homogenize` returns its major-symmetric part and warns when the part dropped is
not negligible; `major_symmetric = false` returns the estimate as the formula
gives it, without projection and without warning:

```@example schemes
C_sym = homogenize(rve, MoriTanaka(matrix = :M), :C)
C_raw = homogenize(rve, MoriTanaka(matrix = :M, major_symmetric = false), :C)
C_sym ≈ C_raw    # true when the estimate is already major-symmetric
```

## [A series of calls: the Hill cache](@id man-hill-cache)

In an anisotropic matrix a Hill tensor is a cubature, about a millisecond, and
it is most of the time of a scheme. A series of calls that keeps the shapes and
the matrix, a sweep of the fractions or of the moduli of the inclusions,
computes the same tensors again at every call. Inside [`with_hill_cache`](@ref),
each of them is computed once and read back afterwards:

```@example hillcache
using MeanFieldHomogenization, TensND

KM = [210.0 80 75 5 4 3; 80 195 90 -2 3 -1; 75 90 220 1 -2 2;
      5 -2 1 60 2.5 1.5; 4 3 -2 2.5 65 -1; 3 -1 2 1.5 -1 55]
C_tri = TensND.from_mandel(KM, CanonicalBasis{3, Float64}())   # a triclinic matrix
function cell(f)
    rve = RVE()
    add_phase!(rve, :M, Sphere(), Dict(:C => C_tri); fraction = :rest)
    add_phase!(rve, :A, Ellipsoid(2.0, 1.0, 0.5), Dict(:C => iso_stiffness(300.0, 150.0)); fraction = f)
    return rve
end

cache = HillCache()
estimates = with_hill_cache(cache) do
    [homogenize(cell(f), MoriTanaka(), :C) for f in 0.03:0.03:0.3]
end
(computed = cache.misses[], read_back = cache.hits[])
```

| | |
| :--- | :--- |
| what is stored | the numerical Hill tensors (residues, nested Gauss–Kronrod, DECUHR) of ellipsoids and cylinders, keyed by the exact shape, frame, matrix, method and tolerances |
| what is not | closed forms (an isotropic matrix: cheaper than a lookup), and any input that is not `Float64`: derivatives go through unchanged |
| results | the bits of the same calls without the cache |
| scope | the calls inside `with_hill_cache`, in every task they start; `HillCache(; maxentries)` bounds the store |

On 100 Mori–Tanaka cells with two families of ellipsoids in a triclinic
matrix, the sweep takes 176 ms without a cache and 3.4 ms with a new one
(`scripts/bench/hill_cache_sweep.jl`). A scheme that iterates on its reference
medium (self-consistent, differential) changes the matrix at every step and
gains nothing from it.

## [Concentration tensors of the phases](@id man-concentration-tensors)

Besides the effective tensor, every scheme estimates the mean strain and the
mean stress of each phase under the macroscopic strain
([theory](@ref th-estimate-concentration)). [`concentration_tensors`](@ref) takes
the same arguments as [`homogenize`](@ref) and returns them all at once, with the
effective tensor they are consistent with:

```@example manconc
using MeanFieldHomogenization, TensND

rve = RVE()
add_phase!(rve, :M, Sphere(), Dict(:C => TensISO{3}(3 * 10.0, 2 * 4.0)); fraction = :rest)
add_phase!(rve, :I, Ellipsoid(1.0, 1.0, 0.3), Dict(:C => TensISO{3}(3 * 40.0, 2 * 25.0)); fraction = 0.3)

ct = concentration_tensors(rve, MoriTanaka(:M), :C)
```

The tensors of a phase are read by name. Under a macroscopic strain
``\boldsymbol E`` or a macroscopic stress ``\boldsymbol\Sigma``,

```@example manconc
A = gradient_gradient_concentration(ct, :I)   # ⟨ε⟩_I = A : E
B = flux_flux_concentration(ct, :I)   # ⟨σ⟩_I = B : Σ
N = property_contribution(ct, :I)        # ⟨σ - C_M : ε⟩_I = N : E
H = inverse_property_contribution(ct, :I)       # ⟨ε - S_M : σ⟩_I = H : Σ
nothing # hide
```

and the two averages hold, ``\sum_r f_r\,\mathbb A_r = \mathbb I`` and
``\mathbb C_M + \sum_r f_r\,\mathbb N_r = \mathbb C^{\mathrm{hom}}``:

```@example manconc
I4 = tens_Id4(Val(3), Val(Float64))
ΣfA = sum(ct.weights[n] * gradient_gradient_concentration(ct, n) for n in keys(ct))
ΣfN = sum(ct.weights[n] * property_contribution(ct, n) for n in keys(ct))
(maximum(abs, components(ΣfA - I4)), maximum(abs, components(ct.properties[:M] + ΣfN - ct.effective)))
```

The contributions are taken relative to the matrix of the scheme, or to any
reference passed as `reference = :PHASE` or as a tensor; the self-consistent
schemes, the bounds and the laminate have no matrix and require it. A crack
family is weighted by its density, its tensors being per unit density, and the
conduction readers ([`gradient_gradient_concentration`](@ref),
[`flux_flux_concentration`](@ref), [`property_contribution`](@ref), …) apply
to `concentration_tensors(rve, scheme, :K)`. The concentration tensors are also
what [`levin_free_gradient`](@ref) and [`levin_preflux`](@ref) need to turn the
free fields of the phases into their macroscopic counterparts
([Levin's theorem](@ref th-levin)): eigengradients and pre-fluxes in
conduction, eigenstrains and prestresses in elasticity, where
[`levin_free_strain`](@ref) and [`levin_prestress`](@ref) are the same two
functions under their elastic names.

## [Distribution shape (Maxwell, PCW)](@id man-distribution-shape)

Two schemes take a **second** shape, describing how the inclusions are placed
rather than what they look like. Maxwell reads it as the envelope of a cluster
that is replaced by one equivalent inclusion; PCW reads it as a distribution
ellipsoid around each inclusion, forbidding closer approach:

```@raw html
<div class="mfh-figure-grid">
<div>
```

**Maxwell**

![A cluster of inclusions replaced by one equivalent inclusion Ω.](../assets/schemes/rve_maxwell.svg)

A cluster of inclusions replaced by one equivalent inclusion Ω.

```@raw html
</div>
<div class="narrow">
```

**Ponte Castañeda–Willis**

![Each flat inclusion inside its own spherical safety domain, the domains paving the space.](../assets/schemes/rve_pcw.svg)

Each flat inclusion inside its own spherical safety domain, the domains paving the space.

```@raw html
</div>
</div>
```

```@example schemes
rve = RVE(; distribution_shape = Ellipsoid(1.0, 1.0, 0.3))   # oblate outer
add_phase!(rve, :M, Sphere(), Dict(:C => iso_stiffness(10.0, 5.0)); fraction = :rest)
add_phase!(rve, :I, Sphere(), Dict(:C => iso_stiffness(20.0, 10.0));
           fraction = 0.3)
homogenize(rve, Maxwell())
```

The `distribution_shape` field is wrapped in `UniformDistribution`. A
future `PairwiseDistribution`, with one shape per pair of phases
[ponte1995, willis1982](@cite), can be added without breaking the public API —
see [`AbstractDistributionShape`](@ref). The two schemes are derived in
[Maxwell](@ref th-scheme-maxwell) and
[Ponte Castañeda–Willis](@ref th-scheme-pcw), and the second page shows why
they coincide for a single shape.

### It belongs to the RVE, and it has no default

Two questions that look alike, and answer differently.

**Why is it on the RVE and not on the scheme?** Because it is microstructure.
The distribution ellipsoid describes the ellipsoidal symmetry of the two-point
statistics of the actual medium [ponte1995](@cite) — a measurable property of
the material, like a phase's shape or its volume fraction. That is what
separates it from the matrix: naming a reference
medium is a *modeling* decision, and the same microstructure is a
matrix/inclusion composite under Mori–Tanaka and a matrix-free aggregate under
the self-consistent scheme. No such thing is true here. The spatial statistics
of an RVE do not change according to which scheme is about to read them.

**Then why do only two schemes read it?** For the same reason [`Voigt`](@ref)
reads no shape at all: a cruder estimate uses less of the microstructure. Being
ignored by eight schemes out of ten is the normal condition of microstructural
data, not a sign that the field is in the wrong place.

!!! warning "An undeclared distribution shape is an error"
    Where the field does differ from a phase geometry is that it has no
    harmless default. With spherical inclusions, a **spherical** distribution
    makes Maxwell and PCW coincide *exactly* with Mori–Tanaka (more generally,
    the three agree whenever every inclusion has the shape of the
    distribution). Supplying one silently would answer the scheme whose whole purpose is the
    distribution with the estimate it generalizes, and say nothing about it.

    So an RVE that declares none raises, the way a matrix-based scheme raises
    when no phase can play the reference medium:

    ```@example schemes
    bare = RVE()                                   # no distribution declared
    add_phase!(bare, :M, Sphere(), Dict(:C => iso_stiffness(10.0, 5.0)); fraction = :rest)
    add_phase!(bare, :I, Sphere(), Dict(:C => iso_stiffness(20.0, 10.0)); fraction = 0.3)
    try
        homogenize(bare, PonteCastanedaWillis())
    catch err                                      # an ArgumentError, naming the collapse
        sprint(showerror, err)
    end
    ```

    A spherical distribution remains a perfectly legitimate modeling choice. It
    just has to be the caller's:

    ```@example schemes
    spheres = RVE(; distribution_shape = Sphere())
    add_phase!(spheres, :M, Sphere(), Dict(:C => iso_stiffness(10.0, 5.0)); fraction = :rest)
    add_phase!(spheres, :I, Sphere(), Dict(:C => iso_stiffness(20.0, 10.0)); fraction = 0.3)
    homogenize(spheres, PonteCastanedaWillis()) ≈ homogenize(spheres, MoriTanaka())   # true, and on purpose
    ```

    With spherical inclusions, this is also the quickest way to check that the
    option is set correctly.

## [Iterative solvers](@id man-schemes-iterative)

The self-consistent schemes describe the other morphology: no phase is a matrix,
every phase is embedded in the medium being sought — which is why a polycrystal
or a granular assembly is homogenized this way and not by Mori–Tanaka.
`SelfConsistent` has no reference-medium field at all, and an RVE whose
fractions are all declared needs no complement phase either:

```@example schemes
C_A, C_B = iso_stiffness(10.0, 5.0), iso_stiffness(40.0, 20.0)
poly = RVE(; closure = :strict)
add_phase!(poly, :A, Sphere(), Dict(:C => C_A); fraction = 0.4)
add_phase!(poly, :B, Sphere(), Dict(:C => C_B); fraction = 0.6)
homogenize(poly, SelfConsistent(), :C)
```

The fixed point has to start somewhere, and with no phase distinguished the
seed is stated on the scheme: `init` accepts `:voigt`, `:reuss`, a phase name or
an explicit tensor. Unset, it is the `:rest` phase when there is one and the
Voigt average otherwise — the latter is what lets the RVE above be solved at
all.

![A tessellation in which no phase surrounds the others](../assets/schemes/rve_self_consistent.svg)

```@example schemes
homogenize(rve, SelfConsistent())                            # built-in damped Picard (default)
homogenize(rve, SelfConsistent(; algorithm = NewtonDefault()))  # built-in Newton-Raphson (dependency-free)

# With NonlinearSolve.jl loaded, any SciML algorithm can be selected:
using NonlinearSolve
homogenize(rve, SelfConsistent(; algorithm = NewtonRaphson(),
                                abstol = 1e-12, maxiters = 200))
homogenize(rve, SelfConsistent(; algorithm = TrustRegion()))

# Auto-resolving: uses NonlinearSolve.TrustRegion() when the extension
# is active, falls back to the built-in NewtonDefault otherwise:
homogenize(rve, SelfConsistent(; algorithm = AutoNonlinear()))
```

Three solver families are available for [`SelfConsistent`](@ref) /
[`AsymmetricSelfConsistent`](@ref):

| Solver | Dependency | Jacobian | Use when |
| :--- | :--- | :--- | :--- |
| [`AndersonDefault`](@ref) (default) | none | — (damped Picard) | always, and especially near a bifurcation: the positive-definite guard and `select_best` track the physical branch |
| [`NewtonDefault`](@ref) | none | `ForwardDiff` on the canonical components | a tight tolerance in few iterations; fails on complex moduli |
| `NonlinearSolve.jl` algorithm, or [`AutoNonlinear`](@ref) | `MeanFieldHomogenizationNonlinearSolveExt` | the SciML algorithm's own | you already depend on SciML and want `TrustRegion`, `LevenbergMarquardt`, … |

`AutoNonlinear` resolves to a SciML algorithm when the extension is loaded and
to the built-in Newton otherwise. It is **not** the default: a root-finder is
not guaranteed to track the physical branch through the SC bifurcation the way
the Picard guard does.

!!! note "Several roots near percolation: how `NewtonDefault` starts"
    The self-consistent equation may have several roots. Beyond the percolation
    of a stiff phase (60 % of spheres a thousand times as stiff as the matrix,
    say), Newton's method started from the matrix heads for a root of negative
    stiffness, which the positivity guard turns into a vanishing Jacobian.
    `NewtonDefault` therefore begins with Picard steps, until the iterate moves by
    less than 1 % of its norm, so that Newton refines the root the Picard
    iteration reaches; these steps count against `maxiters`. In conduction, the
    estimate of spheres is then the root of Bruggeman's equation
    ``\sum_r f_r\,(k_r - k)/(k_r + 2k) = 0`` [bruggeman1935](@cite), which the
    test suite checks.

The same `algorithm` selects the solver of the self-consistent equation in aging
viscoelasticity, `homogenize_alv(rve, SelfConsistent(algorithm = NewtonDefault()), prop; times)`:
the Picard iteration (`AndersonDefault`) or a Newton march through the instants
([Solving the self-consistent equation](@ref th-visco-sc-solve)). Any other
algorithm, and a seed `init`, are refused there.

!!! tip "What an iteration costs, and how to keep it cheap"
    A self-consistent solve reads the phases of the RVE once, then iterates on
    them: in an isotropic reference a step is a few tens of nanoseconds per
    phase and allocates nothing for them ([Performance notes](@ref dev-performance-notes)).
    What remains is paid once per call: building the RVE, choosing the form of
    the asymmetric scheme, and the first compilation for a new kind of RVE. In
    a loop over many evaluations (a parameter sweep, the Gauss points of a
    finite-element computation), build the RVE once and homogenize it again
    rather than rebuilding it, and start each solve from the previous estimate
    with `init`. That shortens the iteration as long as the previous estimate
    lies on the same branch: the same open and closed cracks, the same side of
    percolation.

All three are `ForwardDiff`-compatible — differentiating `homogenize` through a
`NonlinearSolve` algorithm uses an implicit-function-theorem lift, so no nested
`Dual`s ever form (see [`derivative`](@ref) and the
[Nonlinear solvers tutorial](@ref tut-nonlinear-solvers)).

### [Solver tolerances](@id man-schemes-tolerances)

Every iterative solver in the package stops on the additive SciML convention

```math
\lVert x^{(n+1)} - x^{(n)} \rVert \;\le\; \mathrm{abstol} + \mathrm{reltol}\cdot\lVert x^{(n)} \rVert ,
```

with `‖·‖` the **Frobenius norm of the tensor** — the same quantity whatever the
symmetry class and whatever the `algorithm`, so that one `abstol` expresses one
requirement.

| Family | `abstol` | `reltol` | `maxiters` |
| :--- | ---: | ---: | ---: |
| [`SelfConsistent`](@ref), [`AsymmetricSelfConsistent`](@ref) | `1e-12` | `1e-8` | `100` (`50` with `NewtonDefault()`) |
| ALV (aging-viscoelastic) counterparts | `1e-10` | `1e-8` | `200` |
| [`DifferentialScheme`](@ref) (forwarded to the SciML `solve`) | `1e-8` | `1e-6` | → `solve` |
| [`hill_tensor`](@ref) cubature backends | `1e-8` | `1e-6` | `10^6` |

!!! warning "`abstol` alone will not tighten a stiffness iteration"
    A stiffness carries a physical magnitude — tens of GPa — so
    `reltol · ‖C‖` is of order `1e-7` at the default `reltol`. Lowering
    `abstol` to `1e-15` and leaving `reltol` alone therefore changes nothing:
    the relative term still decides. Tighten **both**, or set `abstol = 0` for
    a purely relative test:

    ```@example schemes
    homogenize(poly, SelfConsistent(; abstol = 0.0, reltol = 1e-14, maxiters = 50_000), :C)
    ```

    This matters wherever a converged value is read off rather than plotted —
    percolation thresholds above all, where the fixed point slows down and a
    loose tolerance returns a small positive stiffness that merely tracks the
    tolerance itself.

`abstol = 0` is also the exact translation of Echoes' `epsrel`, whose fixed
point tested `‖X - X_old‖ > epsrel · ‖X_old‖` and had no absolute term at all
(see [Coming from Echoes](@ref tools-from-echoes)).

`select_best` returns the best iterate seen rather than the last one — worth
having when Picard oscillates around a high-contrast fixed point. Non-convergence
is reported through `@debug`, not `@warn`: set
`JULIA_DEBUG=MeanFieldHomogenization` or pass `verbose = true` to surface it.

## Differential scheme

The differential scheme applies the *dilute* step over and over, updating the
reference medium each time — the loop is drawn in
[The differential scheme](@ref th-differential-incorporation).
Two parameters follow from that loop: how many steps (`nsteps`), and in which order
the phases are grown (the **trajectory**).

### Trajectories

```@example schemes
two = RVE()                                                       # a matrix and two phases
add_phase!(two, :M, Sphere(), Dict(:C => iso_stiffness(10.0, 5.0)); fraction = :rest)
add_phase!(two, :I1, Sphere(), Dict(:C => iso_stiffness(40.0, 20.0)); fraction = 0.2)
add_phase!(two, :I2, Ellipsoid(1.0, 1.0, 0.3), Dict(:C => iso_stiffness(1.0, 0.5)); fraction = 0.1)
homogenize(two, DifferentialScheme())                             # Proportional (default)
homogenize(two, DifferentialScheme(; trajectory = Sequential(:I1, :I2)))
homogenize(two, DifferentialScheme(; trajectory = Path(:I1 => τ -> τ^2, :I2 => τ -> 2τ - τ^2)))
homogenize(rve, DifferentialScheme(; trajectory = CustomPath(:I => collect(range(0.0, 1.0; length = 101)))))
```

Every trajectory takes either a `Dict` or the pair form shown above.
For multi-phase RVEs the trajectory choice is *physical* — the schemes
agree in the dilute limit and diverge at finite fractions. Cracks follow
the trajectory like any other phase, their target being the final
density; because they carry no volume they enter the volume balance
differently (see
[The differential scheme](@ref th-differential-scheme)).

### Stiffness or compliance

```@example schemes
homogenize(rve, DifferentialScheme(), :C)                             # stiffness (default)
homogenize(rve, DifferentialScheme(; formulation = :compliance), :C)  # compliance
```

Both integrate the same trajectory and return the same declared
property; they differ only in which variable carries the solver's error
control. Prefer `:compliance` for a medium softening toward percolation
(porous, cracked), `:stiffness` for a stiffening one.

### Solver control

The ODE is solved by the SciML `solve`, with `Tsit5()` by default: it is the
only ODE algorithm MeanFieldHomogenization loads. Any other algorithm of the
`OrdinaryDiffEq` family is passed by `alg` once its package is loaded:
`using OrdinaryDiffEq` brings them all, `using OrdinaryDiffEqVerner` only the
Verner methods. `nsteps` sets **only** the density
of saved points along `τ`; the step size is adaptive and governed by the
tolerances.

```@example schemes
using OrdinaryDiffEq                # or the lighter OrdinaryDiffEqVerner
fine = DifferentialScheme(; alg = Vern9(), abstol = 1e-12, reltol = 1e-10)
long = DifferentialScheme(; maxiters = 10^7)   # unrecognized kwargs go to `solve`
homogenize(rve, fine, :C)
```

Implicit algorithms (`Rosenbrock23()`, `Rodas5P()`, …) work with their default
ForwardDiff Jacobian and time gradient: the right-hand side accepts dual numbers
in the state and in `τ`, so no finite-difference Jacobian is needed.

To follow the effective property *along* the incorporation path rather
than at `τ = 1` only:

```@example schemes
τ, Cs = differential_path(rve, DifferentialScheme(; nsteps = 200), :C)
ks = [k_mu(C)[1] for C in Cs]
(length(τ), first(ks), last(ks))    # 201 points, from the matrix to the composite
```

## Frequency-domain viscoelasticity

Nothing in the schemes above requires real moduli. Complex ones yield the
frequency-domain response of a viscoelastic composite, by the correspondence
principle of [The Laplace-Carson approach](@ref th-laplace-carson):

```@example schemes
δ = 0.05
lossy = RVE()
add_phase!(lossy, :M, Sphere(), Dict(:C => iso_stiffness(10.0 + δ * im / 3, 5.0 + δ * im / 4)); fraction = :rest)
add_phase!(lossy, :I, Sphere(),
           Dict(:C => iso_stiffness(20.0 + δ * im / 3, 10.0 + δ * im / 4));
           fraction = 0.3)

C_eff = homogenize(lossy, MoriTanaka())
eltype(C_eff)
```

All schemes propagate `Complex{Float64}` through their tensor algebra.
The `Im → 0` limit consistently recovers the real-modulus result.

## Time-domain aging viscoelasticity

For full time-domain ALV homogenization (relaxation / creep kernels
`R(t,t')` / `J(t,t')`, possibly aging), pass a [`ViscoLaw`](@ref)
property and a `times` grid to [`homogenize_alv`](@ref):

```@example schemes
function R_iso(t, tp)
    α = 3 * (3.0 + 2.0 * exp(-(t - tp) / 1.0))
    β = 2 * (1.0 + 1.0 * exp(-(t - tp) / 0.5))
    return TensISO{3}(α, β)
end
law_M = ViscoLaw(R_iso, :relaxation)

rve = RVE()
add_phase!(rve, :M, Sphere(), Dict(:C => law_M); fraction = :rest)
add_phase!(rve, :I, Sphere(),
            Dict(:C => heaviside_law(iso_stiffness(20.0, 10.0)));
            fraction = 0.20)

times = collect(range(0.0, 5.0; length = 50))
C_eff = homogenize_alv(rve, MoriTanaka(), :C; times = times)
size(C_eff)                      # six Kelvin–Mandel components at 50 instants
```

See the dedicated [Viscoelasticity manual](@ref man-viscoelasticity) for the
full calculation (aging kernels, cracks, sensitivities, fast paths,
ECHOES validation).

## Sensitivity (ForwardDiff)

The schemes are equally generic in the number type, so an effective property
can be differentiated with respect to any input of its RVE. The closure below
is the minimal form; [Sensitivities](@ref man-sensitivities) describes the
interface that spares writing it.

```@example schemes
using ForwardDiff
df = ForwardDiff.derivative(0.3) do f
    rve = RVE()
    add_phase!(rve, :M, Sphere(), Dict(:C => iso_stiffness(10.0, 5.0)); fraction = :rest)
    add_phase!(rve, :I, Sphere(), Dict(:C => iso_stiffness(20.0, 10.0));
               fraction = f)
    mandel(homogenize(rve, MoriTanaka()))[1, 1]
end
```

Every scheme is differentiable through the fractions, moduli, and
inclusion geometry.

## Element types: nothing to declare

Amounts (volume fractions, crack densities), moduli and geometries each
carry their own element type, promoted only where the values meet. A
plain `RVE()` therefore accepts a `ForwardDiff.Dual` fraction, a
complex one, a symbolic one, and phases whose amounts have *different*
element types:

```@example schemes
C_complex = iso_stiffness(10.0 + 0.1im, 5.0 + 0.05im)
C1 = iso_stiffness(30.0, 15.0)
dual_x = ForwardDiff.Dual(0.2, 1.0)                       # a fraction carrying a derivative
mixed = RVE()
add_phase!(mixed, :M, Sphere(), Dict(:C => C_complex); fraction = :rest)   # complex moduli
add_phase!(mixed, :I, Sphere(), Dict(:C => C_complex);
           fraction = 0.3)                                # real fraction
add_phase!(mixed, :J, Sphere(), Dict(:C => C1);
           fraction = dual_x)                             # Dual fraction
eltype(mixed)
```

The type parameter of `RVE{T,S}` is a **floor for promotion**, not a
cast: `RVE{ComplexF64}()` (or the equivalent `RVE(; T = ComplexF64)`)
widens narrower amounts to `ComplexF64`, but an amount wider than `T` is
stored as it comes, never narrowed. `eltype(rve)` reports the effective
element type, `eltype(typeof(rve))` the declared floor, and
[`promote_rve`](@ref) forces a floor after the fact.

### Complex-valued workflows

Every scheme listed above works with complex moduli, with one exception:
`SelfConsistent(algorithm = NewtonDefault())` differentiates its
residual with `ForwardDiff`, which cannot build a `Dual` over a complex
scalar. Use the default Anderson solver in the frequency domain. The
order-2 anisotropic conductivity kernels
(`hill_order2_3d`, thermal crack COD) rely on `eigen(Symmetric(·))` and
are real-only as well.

## Where to go next

An `RVE` holds the fractions of its phases but not their positions;
[Particle assemblies and N-body schemes](@ref man-assemblies) introduces the
cell that carries them and the two schemes that read them, and
[Multiscale models](@ref man-multiscale) chains cells into one another. The
tutorials [A first homogenization](@ref tut-first-estimate) and
[Bounds and classical schemes](@ref tut-bounds-and-schemes) compare the schemes
of this page on worked examples.

Next in this chapter: [Plane problems](@ref man-plane-problems) — the cells of the plane, in plane strain and in plane stress.
