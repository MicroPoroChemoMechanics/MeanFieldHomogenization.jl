# =============================================================================
#  scheme_types.jl — concrete homogenization-scheme types and the
#  differential-trajectory hierarchy.
#
#  Each scheme is a subtype of `HomogenizationScheme`; bounds and one-shot
#  schemes are singletons (`Voigt`, `MoriTanaka`, …) while the iterative ones
#  (`SelfConsistent`, `AsymmetricSelfConsistent`, `DifferentialScheme`) carry
#  configuration. Solver algorithms for the self-consistent family are
#  themselves marker types (`AndersonDefault`, `NewtonDefault`, plus any
#  algorithm provided by the SciML `NonlinearSolve` weak extension).
# =============================================================================

"""
    HomogenizationScheme

Supertype for every mean-field homogenization scheme. Concrete subtypes:

- bounds — [`Voigt`](@ref), [`Reuss`](@ref) ;
- one-shot with matrix — [`Dilute`](@ref), [`DiluteDual`](@ref),
  [`MoriTanaka`](@ref), [`Maxwell`](@ref), [`PonteCastanedaWillis`](@ref) ;
- iterative — [`SelfConsistent`](@ref), [`AsymmetricSelfConsistent`](@ref) ;
- trajectory-based — [`DifferentialScheme`](@ref).
"""
abstract type HomogenizationScheme end

# ── Bounds ───────────────────────────────────────────────────────────────────

"""
    Voigt() <: HomogenizationScheme

Voigt (uniform-strain) upper bound: ``\\langle \\mathbb{C} \\rangle``.
"""
struct Voigt <: HomogenizationScheme end

"""
    Reuss() <: HomogenizationScheme

Reuss (uniform-stress) lower bound: ``\\langle \\mathbb{S} \\rangle^{-1}``.
"""
struct Reuss <: HomogenizationScheme end

# ── Exact periodic solutions (require an ordered cell, not an RVE) ───────────

"""
    Laminated() <: HomogenizationScheme

Exact solution of the periodic **multilayer** unit cell — a stack of parallel
layers of common normal ``\\underline{n}``, with no matrix and no reference medium. Applies
to a `Laminate` cell, not to an [`RVE`](@ref).

Unlike every other scheme in this file it is not an estimate: for a laminate
it *is* the answer,

```math
\\mathbb{C}^{\\mathrm{hom}} = \\langle\\mathbb{Q}\\rangle
 + \\langle\\mathbb{C} : \\mathbb{P}\\rangle : \\langle\\mathbb{P}\\rangle^{\\dagger}
   : \\langle\\mathbb{P} : \\mathbb{C}\\rangle ,
```

with ``\\mathbb{P}_i`` the flat-inclusion Hill tensor of layer ``i`` and
``\\mathbb{Q}_i = \\mathbb{C}_i - \\mathbb{C}_i:\\mathbb{P}_i:\\mathbb{C}_i``. Serves elasticity and transport, and accepts
imperfect interfaces of spring / membrane / Kapitza / surface-conductive
type. See the theory page on the laminate and [backus1962](@citet).
"""
struct Laminated <: HomogenizationScheme end

# ── One-shot schemes (require a matrix phase) ────────────────────────────────

"""
    Dilute() <: HomogenizationScheme

Dilute scheme: ``\\mathbb{C}^{\\mathrm{hom}} = \\mathbb{C}_0 + \\sum_i f_i\\,\\mathbb{N}_i``
where ``\\mathbb{N}_i = (\\mathbb{C}_i - \\mathbb{C}_0):\\mathbb{A}_{\\varepsilon\\varepsilon,i}``
is the size-independent stiffness contribution
[eshelby1957, kachanov2018](@cite). It is the non-interaction approximation of
Kachanov and Sevostianov in its version formulated in stiffnesses.
"""
struct Dilute{M} <: HomogenizationScheme
    matrix::M
end
Dilute(matrix::Union{Nothing, Symbol}) = Dilute{typeof(matrix)}(matrix)
Dilute(; matrix::Union{Nothing, Symbol} = nothing) = Dilute(matrix)

"""
    DiluteDual() <: HomogenizationScheme

Dual dilute scheme on the compliance:
``\\mathbb{S}^{\\mathrm{hom}} = \\mathbb{S}_0 + \\sum_i f_i\\,\\mathbb{H}_i``,
returning ``\\mathbb{C}^{\\mathrm{hom}} = (\\mathbb{S}^{\\mathrm{hom}})^{-1}``. It is the non-interaction
approximation (NIA) of Kachanov and Sevostianov in its version formulated in
compliances, the one their works on cracks call the NIA [kachanov2018](@cite).
"""
struct DiluteDual{M} <: HomogenizationScheme
    matrix::M
end
DiluteDual(matrix::Union{Nothing, Symbol}) = DiluteDual{typeof(matrix)}(matrix)
DiluteDual(; matrix::Union{Nothing, Symbol} = nothing) = DiluteDual(matrix)

"""
    MoriTanaka(matrix = nothing, major_symmetric = true) <: HomogenizationScheme
    MoriTanaka(; matrix = nothing, major_symmetric = true)

Mori-Tanaka scheme [mori1973, christensen1990](@cite). `matrix` names the phase
that plays the reference medium.

The raw estimate is ``\\mathbb{C}_0 + \\mathbb{N} : \\langle \\mathbb{A} \\rangle^{-1}``, a
product of tensors that do not commute. With inclusion families of different
shapes or orientations it is not major-symmetric [benveniste1991](@cite), although an
effective property deriving from an energy is: a known defect of the scheme.

- `major_symmetric = true` (default): the major-symmetric part of the raw estimate is
  returned, as in Echoes, with a warning that gives the relative size of the part
  dropped when it exceeds ``10^{-5}``.
- `major_symmetric = false`: the raw estimate is returned as it is, without
  projection and without warning. In conduction the property is a second-order
  tensor and the symmetry in question is that of the tensor itself.
"""
struct MoriTanaka{M} <: HomogenizationScheme
    matrix::M
    # Read once per evaluation, after the solve: a run-time branch on the field
    # costs nothing next to it.
    major_symmetric::Bool
end
MoriTanaka(matrix::Union{Nothing, Symbol}, major_symmetric::Bool = true) =
    MoriTanaka{typeof(matrix)}(matrix, major_symmetric)
MoriTanaka(; matrix::Union{Nothing, Symbol} = nothing, major_symmetric::Bool = true) =
    MoriTanaka(matrix, major_symmetric)

"""
    Maxwell() <: HomogenizationScheme

Maxwell homogenization, using the RVE's distribution shape as the
reference for the Hill polarization tensor.
"""
struct Maxwell{M} <: HomogenizationScheme
    matrix::M
end
Maxwell(matrix::Union{Nothing, Symbol}) = Maxwell{typeof(matrix)}(matrix)
Maxwell(; matrix::Union{Nothing, Symbol} = nothing) = Maxwell(matrix)

"""
    PonteCastanedaWillis() <: HomogenizationScheme

The scheme of [ponte1995](@citet) — distribution-shape-aware
generalization of Mori-Tanaka.
"""
struct PonteCastanedaWillis{M} <: HomogenizationScheme
    matrix::M
end
PonteCastanedaWillis(matrix::Union{Nothing, Symbol}) = PonteCastanedaWillis{typeof(matrix)}(matrix)
PonteCastanedaWillis(; matrix::Union{Nothing, Symbol} = nothing) = PonteCastanedaWillis(matrix)

# ── N-body schemes (act on a `ParticleAssembly`, not on an `RVE`) ────────────
#
# Both types are declared here so that the scheme hierarchy stays in one file
# and `SCHEME_ALIAS` can reach them, but their `_evaluate` methods live in the
# `Assemblies` sub-module — the same split as `Laminated`, whose kernel lives
# in `Laminates`.  Neither scheme accepts an `RVE`: a bag of volume fractions
# does not say where the inclusions are, and that is exactly the information
# these two models are about.

"""
    ClusterModel(; cluster_radius = nothing, kwargs...) <: HomogenizationScheme

Cluster model of [molinari1996](@citet): an N-body
scheme in which the mean strain of every inclusion is solved for, accounting
for the pairwise interaction with every neighbor inside a cluster of radius
``R_c``, on top of the interaction with the matrix.

Acts on a [`ParticleAssembly`](@ref MeanFieldHomogenization.Assemblies.ParticleAssembly), not on an `RVE`. Writing
``\\Delta\\mathbb{C}_K = \\mathbb{C}_K - \\mathbb{C}_0``, with ``\\mathbb{C}_0`` the matrix,
the concentration tensors of the families solve

```math
\\sum_K \\mathbb{M}_{IK} : \\mathbb{A}_K = \\mathbb{I} ,\\qquad
\\mathbb{M}_{IK} = \\delta_{IK}\\,\\mathbb{I}
  + \\big[\\bar{\\mathbb{T}}^{IK} + (\\delta_{IK} - f_K)\\,\\mathbb{P}_0\\big] : \\Delta\\mathbb{C}_K ,
```

with ``\\bar{\\mathbb{T}}^{IK}`` the sum of the pairwise interaction tensors
([`interaction_tensor`](@ref MeanFieldHomogenization.Interactions.interaction_tensor)) over the cluster. `cluster_radius` overrides the
cutoff carried by the assembly's [`PeriodicBox`](@ref MeanFieldHomogenization.Assemblies.PeriodicBox).

Reducing the cluster to a single inclusion (`cluster_radius = 0`) makes every
``\\bar{\\mathbb{T}}`` vanish and the scheme degenerates **exactly** onto
[`MoriTanaka`](@ref) — the identity proved in Appendix C of the paper, and the
sharpest available check on an implementation.
"""
struct ClusterModel{K <: NamedTuple} <: HomogenizationScheme
    options::K
end
ClusterModel(; kwargs...) = ClusterModel(NamedTuple(kwargs))

"""
    EquivalentInclusion(; order = 0, kwargs...) <: HomogenizationScheme

Equivalent inclusion method in the variational (Galerkin) form of
[brisard2014](@cite) — a Galerkin discretization of the
weak form of the Lippmann-Schwinger equation, with the polarization taken
piecewise constant over each inclusion at `order = 0`.

Acts on a [`ParticleAssembly`](@ref MeanFieldHomogenization.Assemblies.ParticleAssembly). The polarizations solve

```math
\\Big[(\\mathbb{C}_a - \\mathbb{C}_0)^{-1} + \\mathbb{P}_a - f_a\\,\\mathbb{P}_\\Omega\\Big] : \\boldsymbol{\\tau}_a
 + \\sum_{b \\ne a}\\Big[\\mathbb{T}^{ab} - f_b\\,\\mathbb{P}_\\Omega\\Big] : \\boldsymbol{\\tau}_b = \\boldsymbol{E} ,
```

and the apparent stiffness follows from
``\\mathbb{C}^{\\mathrm{app}}:\\boldsymbol{E} = \\mathbb{C}_0:\\boldsymbol{E} + \\sum_a f_a\\,\\boldsymbol{\\tau}_a``. The term in
``\\mathbb{P}_\\Omega``, the Hill tensor of the SVE domain itself, is what
implements the mixed boundary conditions of the paper — with
[`MixedBC`](@ref MeanFieldHomogenization.Assemblies.MixedBC) no periodization and no conditionally convergent lattice sum
are needed.

Because the method minimizes a Hashin-Shtrikman functional over a
finite-dimensional space, the estimate is a **rigorous bound** on the apparent
stiffness whenever the matrix is stiffer (upper bound) or softer (lower bound)
than every inhomogeneity — see [`eim_bound_type`](@ref MeanFieldHomogenization.Assemblies.eim_bound_type).

[brisard2014](@citet) note in their §3.1 that at `order = 0` their influence
pseudotensors coincide with the interaction tensors of
[berveiller1987](@citet) and
[molinari1996](@citet); the two schemes of this
package accordingly share [`interaction_tensor`](@ref MeanFieldHomogenization.Interactions.interaction_tensor) and agree on a periodic
assembly with the same cutoff.
"""
struct EquivalentInclusion{K <: NamedTuple} <: HomogenizationScheme
    options::K
end
EquivalentInclusion(; kwargs...) = EquivalentInclusion(NamedTuple(kwargs))

"""
    MultipoleExpansion(; nmax = 3, kwargs...) <: HomogenizationScheme

Multipole expansion method of [kushch2013](@citet): an N-body scheme in which
the field around every inclusion is expanded in solid harmonics up to the
degree `nmax`, the expansion of each inclusion being carried to the center of
the others, where it adds to the remote field they receive.

Acts on a [`ParticleAssembly`](@ref MeanFieldHomogenization.Assemblies.ParticleAssembly) of spheres in an isotropic
matrix. Each sphere is a ball (an `Ellipsoid` of equal semi-axes) with an
isotropic property, or a [`LayeredSphere`](@ref MeanFieldHomogenization.LayeredSpheres.LayeredSphere), which brings its
layers and its interface models with it.

Where [`ClusterModel`](@ref) and [`EquivalentInclusion`](@ref) keep one uniform
polarization per inclusion, this scheme converges to the exact field of the
assembly as `nmax` grows; `nmax = 1` keeps the dipoles alone. The effective
property follows from the dipoles: a finite assembly bounded by
[`MixedBC`](@ref MeanFieldHomogenization.Assemblies.MixedBC) is replaced by the homogeneous inclusion of the same shape
sending the same far field, which is the argument of the scheme of
[Maxwell](@ref th-scheme-maxwell); a periodic assembly needs no such closure.

The number of unknowns is ``N\\,n_{\\max}(n_{\\max}+2)`` for ``N`` particles, and
the system is dense: the degree needed grows as the particles come close to
each other.
"""
struct MultipoleExpansion{K <: NamedTuple} <: HomogenizationScheme
    options::K
end
MultipoleExpansion(; kwargs...) = MultipoleExpansion(NamedTuple(kwargs))

# ── Self-consistent solvers (built-in markers) ───────────────────────────────

"""
    AndersonDefault()

Marker selecting the built-in fixed-point solver: Picard iterations, relaxed
by the keyword `damping` (default for [`SelfConsistent`](@ref)).  Pure Julia,
Dual-safe.
"""
struct AndersonDefault end

"""
    NewtonDefault()

Marker selecting the built-in Newton-Raphson solver with ForwardDiff
Jacobian (alternative to [`AndersonDefault`](@ref)).
"""
struct NewtonDefault end

"""
    AutoNonlinear()

Marker selecting an **auto-resolving** nonlinear solver: at each call it
checks, at runtime, whether the weak extension
`MeanFieldHomogenizationNonlinearSolveExt` is active (`Base.get_extension`) — i.e.
whether `NonlinearSolve.jl` has been loaded into the session, by an
explicit `using NonlinearSolve` or through another package that loads it.
MeanFieldHomogenization itself does not: it depends on
`OrdinaryDiffEqTsit5` alone, which does not load `NonlinearSolve.jl`.

- If active, it dispatches to a globalized SciML algorithm
  (`NonlinearSolve.TrustRegion()` — chosen over a plain `NewtonRaphson()`
  for its better robustness near the self-consistent bifurcation),
  through the same ForwardDiff-safe path (implicit-function-theorem
  lift) as any other `NonlinearSolve.jl` algorithm passed explicitly.
- Otherwise it falls back to the dependency-free built-in
  [`NewtonDefault`](@ref).

This gives a solver choice that always works, with or without
`NonlinearSolve.jl` explicitly requested.

`AutoNonlinear` is **not** the default of [`SelfConsistent`](@ref) /
[`AsymmetricSelfConsistent`](@ref) (which remains
[`AndersonDefault`](@ref)): this is a *numerical-robustness* choice, not
a dependency-cost one — the porous-percolation regime relies on the
Picard positive-definite guard and `select_best` to track the physical
branch through the bifurcation, a property a root-finder does not share.
Pass `algorithm = AutoNonlinear()` explicitly to opt in.
"""
struct AutoNonlinear end

"""
    SelfConsistent(; algorithm = AndersonDefault(), init = nothing, kwargs...) <: HomogenizationScheme

Self-consistent scheme — the morphology in which **no phase is a matrix**, so
this scheme carries no reference-medium field at all and runs on an RVE that
designates none.

The `algorithm` selects the non-linear solver; default is the built-in Anderson
acceleration. Any solver from the SciML `NonlinearSolve.jl` package can be
passed once `using NonlinearSolve` activates the weak extension
`MeanFieldHomogenizationNonlinearSolveExt`.

`init` is the starting iterate. Unset, it is the phase taking up the volume
complement when the RVE names one, and the Voigt average otherwise — the latter
being what lets an RVE with no complement phase be solved at all. It also
accepts `:voigt`, `:reuss`, a phase name, or an explicit tensor. A phase named
`:voigt` or `:reuss` wins over the keyword: a phase name is the caller's data.

!!! note "The seed picks the path, not the answer"
    Away from percolation the fixed point is unique and every seed reaches it:
    measured over a porous RVE at ``f \\in \\{0.1, 0.3, 0.45, 0.6\\}`` and a stiff one at
    ``f \\in \\{0.1, 0.3, 0.5, 0.7\\}``, a Voigt seed and a phase seed agree to `1e-9` or
    better. They part only next to the porous percolation threshold (``f = 0.49``,
    ``0.52``), where the stiffness has collapsed to `~1e-4` against a solid at
    `72` and the damped Picard crawls along a degenerate fixed point;
    `NewtonDefault` agrees to `1e-7` even there. On a deeply percolated oblate
    RVE the Voigt start also makes `TrustRegion` stop where the
    Jacobian is exactly singular. Hence the default above.

!!! warning "The seed also sets a floor"
    Every solver keeps each component of its iterate above
    ``\\sqrt{\\epsilon_{\\mathrm{mach}}}`` times the largest component of the seed (and above
    ``10^{-12}``): the positive-definiteness guard that keeps the iteration off
    the null fixed point near percolation. A solution with a smaller component
    is out of reach — the iteration stops on the floor, and the result is wrong
    without notice. With the default seed of a solid around `1`, that floor is
    about `1e-8`. When the moduli of the RVE lie far below the seed — soft
    interfaces, a loose granular assembly — seed with a tensor of the order of
    the expected solution, for instance `init = iso_stiffness(kt, kt)`.

Standard kwargs forwarded to the solver: `abstol`, `reltol`, `maxiters`,
`damping`, `verbose`, `select_best`. Convergence is declared when
``\\|\\Delta x\\| \\le \\mathrm{abstol} + \\mathrm{reltol}\\,\\|x\\|`` (defaults `abstol = 1e-12`, `reltol = 1e-8`);
pass `abstol = 0` for a purely relative test. Because the stiffness carries a
physical magnitude, it is `reltol` and not `abstol` that binds in the usual
case — see [`_solve_sc`](@ref) and the
[schemes manual](../manual/schemes.md#Solver-tolerances).
"""
struct SelfConsistent{A, I, K <: NamedTuple} <: HomogenizationScheme
    algorithm::A
    init::I
    options::K
end
SelfConsistent(; algorithm = AndersonDefault(), init = nothing, kwargs...) =
    SelfConsistent(algorithm, init, NamedTuple(kwargs))

"""
    AsymmetricSelfConsistent(; algorithm = AndersonDefault(), kwargs...) <: HomogenizationScheme

Asymmetric self-consistent scheme: iterates in stiffness or compliance
space depending on the matrix-vs-Voigt-bound contrast, providing a
better behavior than [`SelfConsistent`](@ref) in matrix-stiff /
inclusion-soft regimes.

`algorithm` and `init` mean exactly what they do for [`SelfConsistent`](@ref),
and the same solver kwargs apply — `abstol`, `reltol`, `maxiters`, `damping`,
`verbose`, `select_best`, with the same ``\\|\\Delta x\\| \\le \\mathrm{abstol} + \\mathrm{reltol}\\,\\|x\\|`` test and
the same defaults. Unlike `SelfConsistent` it does carry a reference medium,
because deciding between the stiffness and the compliance form is a comparison
against that phase.
"""
struct AsymmetricSelfConsistent{A, M, I, K <: NamedTuple} <: HomogenizationScheme
    algorithm::A
    matrix::M
    init::I
    options::K
end
AsymmetricSelfConsistent(
    matrix::Union{Nothing, Symbol} = nothing;
    algorithm = AndersonDefault(), init = nothing, kwargs...
) = AsymmetricSelfConsistent(algorithm, matrix, init, NamedTuple(kwargs))

# ── Differential scheme + trajectories ───────────────────────────────────────

"""
    DifferentialTrajectory

Supertype describing the path through the multi-phase volume-fraction
space used by the [`DifferentialScheme`](@ref) scheme. Concrete subtypes:

- [`Proportional`](@ref) (default) — every phase grows linearly with
  the fictitious incorporation time ``\\tau \\in [0, 1]``, all phases reaching
  their target simultaneously.
- [`Sequential`](@ref) — phases are introduced one after the other in
  the user-supplied order, each occupying a contiguous slice of `τ`.
- [`CustomPath`](@ref) — explicit per-phase trajectory as a vector of
  monotone non-decreasing values; piecewise-linear interpolated along
  ``\\tau \\in [0, 1]``.
- [`Path`](@ref) — explicit per-phase trajectory as a callable
  `τ -> f(τ)` (auto-differentiated by `ForwardDiff`); the natural API
  for the multi-phase incorporation-sequence ODE
  [norris1985](@cite).
"""
abstract type DifferentialTrajectory end

"""
    Proportional() <: DifferentialTrajectory

All phases grow proportionally during the differential integration.
"""
struct Proportional <: DifferentialTrajectory end

"""
    Sequential(order::Vector{Symbol}) <: DifferentialTrajectory

Introduce phases in the given `order`. The first phase ramps from 0 to
its target fraction over the steps it owns, then is frozen; the next
phase ramps over its allotted steps; and so on.
"""
struct Sequential <: DifferentialTrajectory
    order::Vector{Symbol}
end
Sequential(first::Symbol, rest::Symbol...) = Sequential(Symbol[first, rest...])

"""
    CustomPath(path::Dict{Symbol, <:AbstractVector{<:Real}}) <: DifferentialTrajectory
    CustomPath(:phase => values, ...)

Explicit per-phase trajectory. `path[:phase]` must be a length-`N`
monotone vector with `path[:phase][1] = 0` and `path[:phase][end] = 1`,
where `N` is the number of differential steps.

The pair form is a convenience constructor for the same thing:
`CustomPath(:I1 => [0.0, 0.5, 1.0], :I2 => [0.0, 0.2, 1.0])`.
"""
struct CustomPath{D <: AbstractDict{Symbol, <:AbstractVector{<:Real}}} <: DifferentialTrajectory
    path::D
end
CustomPath(first::Pair{Symbol}, rest::Pair{Symbol}...) =
    CustomPath(Dict(first, rest...))

"""
    Path(path::Dict{Symbol, <:Function}) <: DifferentialTrajectory
    Path(:phase => τ -> f(τ), ...)

Explicit per-phase trajectory as a callable.  `path[:phase]` is a
function of the fictitious incorporation time ``\\tau \\in [0, 1]`` returning
the **effective volume fraction ratio** ``f_i(\\tau)/f_i^{\\infty} \\in [0, 1]`` for
solid phases, or the **density ratio** ``\\varepsilon_i(\\tau)/\\varepsilon_i^{\\infty}`` for crack
phases — ``f(0) = 0``, ``f(1) = 1``, monotone non-decreasing.

The derivative ``\\mathrm{d}f/\\mathrm{d}\\tau`` is computed by `ForwardDiff.derivative` at
each ODE step.  This is the natural API for the multi-phase DEM
incorporation-sequence ODE :

```math
\\frac{\\mathrm{d}\\mathbb{C}^{\\mathrm{hom}}}{\\mathrm{d}\\tau}
  = \\sum_i \\frac{\\mathrm{d}\\varphi_i}{\\mathrm{d}\\tau}\\,
            (\\mathbb{C}_i - \\mathbb{C}^{\\mathrm{hom}}):\\mathbb{A}_i^{\\mathrm{dil}}(\\mathbb{C}^{\\mathrm{hom}})
```

with the volumetric balance
``[\\mathrm{d}\\varphi] = (\\mathbb{1} - [f]\\,\\mathbf{U}^{\\!T})^{-1}[\\mathrm{d}f]`` (Sherman-
Morrison) inverted at each ``\\tau`` to translate user-supplied ``f_i(\\tau)``
into the increments ``\\mathrm{d}\\varphi_i/\\mathrm{d}\\tau``.

The single-phase case is degenerate (``f_1`` itself serves as ``\\tau``) and
does not require a `Path` — the default [`Proportional`](@ref) is
sufficient.

The pair form is a convenience constructor for the same thing:

```julia
Path(:I1 => τ -> τ^2, :I2 => τ -> 2τ - τ^2)
```
"""
struct Path{D <: AbstractDict{Symbol, <:Function}} <: DifferentialTrajectory
    path::D
end
Path(first::Pair{Symbol}, rest::Pair{Symbol}...) = Path(Dict(first, rest...))

"""
    DifferentialScheme(; trajectory = Proportional(), nsteps::Int = 100,
                         abstol::Real = 1e-8, reltol::Real = 1e-6,
                         alg = nothing, formulation = :stiffness, kwargs...)

Differential scheme : integrates the Norris ODE on the fictitious
incorporation time ``\\tau \\in [0, 1]`` [norris1985](@cite) :

```math
\\frac{\\mathrm{d}\\mathbb{C}^{\\mathrm{hom}}}{\\mathrm{d}\\tau}
  = \\sum_i \\frac{\\mathrm{d}\\varphi_i}{\\mathrm{d}\\tau}\\,
            (\\mathbb{C}_i - \\mathbb{C}^{\\mathrm{hom}}):\\mathbb{A}_i^{\\mathrm{dil}}(\\mathbb{C}^{\\mathrm{hom}})
```

with the volume balance
``[\\mathrm{d}f] = (\\mathbb{1} - [f]\\,\\mathbf{U}^{\\!T})[\\mathrm{d}\\varphi]`` inverted by Sherman-
Morrison so the user supplies effective volume fractions ``f_i(\\tau)``
along the chosen `trajectory`.

# Keyword arguments

- `trajectory` — one of [`Proportional`](@ref), [`Sequential`](@ref),
  [`CustomPath`](@ref), [`Path`](@ref).  Default `Proportional()`.
- `formulation` — `:stiffness` (default) integrates the ODE above;
  `:compliance` integrates its exact dual
  ``\\mathrm{d}\\mathbb{S}^{\\mathrm{hom}}/\\mathrm{d}\\tau =
  \\sum_i \\dot\\varphi_i\\,\\mathbb{H}_i(\\mathbb{S}^{\\mathrm{hom}})``
  and inverts the result, so both return the same declared property.
  The two agree analytically (``\\mathbb{H} = -\\mathbb{S}:\\mathbb{N}:\\mathbb{S}``) and differ only in
  which variable carries the solver's error control: prefer
  `:compliance` for a medium softening toward percolation (porous,
  cracked), `:stiffness` for a stiffening one.
- `nsteps` — density of save points along `τ` (passed as `saveat` to
  the SciML ODE solver).  The integration step is controlled by
  `abstol` / `reltol`, **not** by `nsteps`.  See
  [`differential_path`](@ref) to read the saved states back.
- `abstol`, `reltol` — ODE solver tolerances (forwarded to the SciML
  `solve`).
- `alg` — explicit ODE algorithm.  `nothing` selects `Tsit5()` (5th
  order adaptive Runge-Kutta), the only one MeanFieldHomogenization loads.
  Any other algorithm of the `OrdinaryDiffEq` family is accepted once its
  package is loaded in the session: `using OrdinaryDiffEq` for all of
  them, or one family alone (`using OrdinaryDiffEqVerner` for `Vern9()`,
  `using OrdinaryDiffEqRosenbrock` for `Rodas5P()`).  Implicit
  algorithms (`Rosenbrock23()`, `Rodas5P()`) work with their default
  ForwardDiff Jacobian and time gradient: the right-hand side accepts dual
  numbers in the state and in `τ`.
- `kwargs...` — any other keyword is forwarded verbatim to the SciML
  `solve` (`maxiters`, `dtmax`, `dt`, `callback`, …).
"""
struct DifferentialScheme{P <: DifferentialTrajectory, M, K <: NamedTuple} <:
    HomogenizationScheme
    trajectory::P
    matrix::M
    options::K
end
DifferentialScheme(
    matrix::Union{Nothing, Symbol} = nothing;
    trajectory = Proportional(),
    nsteps::Int = 100,
    abstol::Real = 1.0e-8,
    reltol::Real = 1.0e-6,
    alg = nothing,
    formulation::Symbol = :stiffness,
    kwargs...
) =
    DifferentialScheme(
    trajectory,
    matrix,
    (; nsteps, abstol, reltol, alg, formulation, kwargs...)
)
