# [Performance vs Echoes](@id dev-benchmarks)

!!! info "Before this page"
    [Performance notes](@ref dev-performance-notes), for the paths timed below,
    and [Cross-validation against Echoes](@ref dev-validation), for the accuracy
    of the same runs.

Every number on this page is read from a JSON file written by a script of the
repository, and can be measured again by anyone with the commands of the last
section. Both codes run on the same machine, one thread each, timed by
BenchmarkTools' `@belapsed` (the minimum of the samples); Echoes is called
through its Python API, from Python modules that also run on their own.
``t(E)/t(J) > 1`` means that `MeanFieldHomogenization` is faster; a ratio below
1 is in bold. The *gap* is the largest relative difference between the two
results, so that each ratio compares two computations of the same number.

## What each code covers

The timings compare what both codes compute; this table lists what each one covers,
from Echoes' Python API and manual and from the modules of `MeanFieldHomogenization`.
A dash marks what a code does not provide.

| | Echoes | `MeanFieldHomogenization` |
| :--- | :--- | :--- |
| **Physics**: linear elasticity | 3D and 2D | 3D and 2D |
| conduction, diffusion (second order) | yes | yes |
| linear viscoelasticity | complex moduli; aging, in time | complex moduli; non-aging in the Laplace–Carson domain with numerical inversion, and a catalog of rheological models; aging, in time |
| poroelasticity | through the schemes | Biot tensor and modulus, effective stress |
| nonlinear homogenization | strength domains and elastoplastic response of porous media by secant moduli | secant methods on any linear scheme, incremental tangent and affine formulations, polycrystals, strength domains of porous and frictional media, damage by the growth of microcracks; phase laws written as residuals or potentials, tangents by automatic differentiation |
| **Heterogeneities**: sphere, spheroid, ellipsoid, cylinder | yes | yes |
| cracks | elliptic cracks: flat limit, crack compliance, densities | elliptic and ribbon cracks: opening and compliance tensors, intensity factors, densities |
| layered inclusions | ``n``-layer sphere with spring or Gurtin–Murdoch interfaces | ``n``-layer sphere and confocal ``n``-layer spheroid with imperfect interfaces; periodic laminates |
| user-defined inclusions | user inclusion | custom inclusions, inclusions computed by finite elements or by a trained network |
| **Reference medium**: isotropic | closed forms | closed forms |
| anisotropic | residues, cubature | residues, nested Gauss–Kronrod quadrature, DECUHR cubature; closed form for a spheroid coaxial with a transversely isotropic medium |
| **Schemes**: Voigt, Reuss, dilute and dual dilute, Mori–Tanaka, self-consistent and asymmetric self-consistent, PCW, Maxwell, differential | yes | yes |
| interaction schemes (cluster model, equivalent inclusion method) | — | yes |
| orientation distributions | by symmetrization | by symmetrization and orientation averages |
| **Outputs**: concentration tensors | yes | yes |
| derivatives of the effective tensor | closed form for an isotropic reference, quadrature otherwise | automatic differentiation through every computation |
| symbolic computation | — | `Symbolics`, `SymPy`, where the algorithm has no branch on a value |
| **Use**: constitutive law in a finite-element code | — | Ferrite, FEniCSx |
| graphical interface | — | MFH Studio |
| language, distribution, license | Python on a C++ core; prebuilt wheels; academic, non-commercial | Julia; General registry; MIT |

## Kernels

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
machine_line("benchmark_kernels.json")
```

### Hill tensor ``\mathbb{P}``

The Julia back-end is the default one unless the case names another.

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
kernel_table("hill")
```

### Crack compliance ``\mathbb{H}``

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
kernel_table("crack")
```

### Conductivity ``\mathbb{P}^{(2)}``

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
kernel_table("conduction")
```

### Derivative ``\partial\mathbb{P}/\partial\mathbb{C}``

ForwardDiff through [`hill_tensor`](@ref) on the Julia side, Echoes'
`hill_derivative` on the other (a closed form for an isotropic medium).

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
kernel_table("derivative")
```

## Schemes

Whole homogenizations of the same RVEs, with the same tolerances on both sides:
numerical Hill tensors to a relative ``10^{-6}`` (absolute ``10^{-8}``), fixed
points to a relative ``10^{-8}``. The aging viscoelastic cases discretize a
Maxwell matrix on 11 instants.

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
machine_line("benchmark_schemes_speed.json")
```

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
scheme_table()
```

The differential scheme is not the same algorithm on both sides: Echoes takes
1000 explicit first-order steps, `MeanFieldHomogenization` integrates adaptively
to a relative ``10^{-8}``, hence a gap of a few ``10^{-5}``, the error of the
first-order steps.

### Aging viscoelasticity on a realistic grid

The cases of the aging viscoelastic comparison script (`scripts/bench_echoes/alv_harness`, its
`README.md` describes them): spheres and spheroids, aligned and tilted, transversely
isotropic laws about tilted axes, orientation averages, conduction, two-scale chains,
tilted elliptic cracks, the asymmetric self-consistent scheme, and every scheme of Echoes
on two cells per order that mix families of different shapes, orientations and laws, on
50 instants. Both codes start from the same closed-form kernels; Echoes calls them through
Python at each pair of instants. `MeanFieldHomogenization` computes each scheme in the
symmetry class of its operators ([Aging viscoelastic operators and histories](@ref man-volterra-operators)),
the class its result is stored in, in elasticity and in conduction alike.

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
machine_line("alv_harness_n50.json")
```

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
alv_table("alv_harness_n50.json")
```

### The three-scale strength model: the same approach, two stopping rules

The model of [Quasi-brittle strength of cement paste and mortar](@ref app-strength) computes a strength and its
derivative with respect to the shear modulus of one family of hydrate needles.
Both codes take the same approach, described on the page of the model: the self-consistent
foam is first converged with the needles averaged isotropically, whose Hill
tensors are closed forms, and the 20 transversely isotropic families start from
that estimate. They stop differently. Echoes takes a single step over the
families and obtains the derivative there, with numerical Hill tensors to
``10^{-3}``. `MeanFieldHomogenization` iterates the families to convergence,
the derivative included through dual numbers, every Hill tensor to
``10^{-6}``. The second row starts the families from the hydrate stiffness
instead, the direct approach kept to validate the first
([Validating the angular discretization](@ref app-strength-validation)); both rows
reach the same strength.

```@eval
using MeanFieldHomogenization
include(joinpath(pkgdir(MeanFieldHomogenization), "docs", "benchmark_tables.jl"))
scheme_table(; strength = true)
```

## What the numbers say

- **Closed forms against Echoes' calls.** On an isotropic medium both codes
  evaluate a closed form, and a Hill tensor costs tens of nanoseconds in Julia
  against tens of milliseconds through Echoes' Python API; the isotropic
  schemes inherit the factor.
- **Same algorithm, comparable speed.** Residues against residues on a
  triclinic medium, and the anisotropic conductivity, differ by a factor
  1.2 to 2. The cubature `:decuhr` on the rotated triclinic ellipsoid takes
  the time of Echoes' residues.
- **The cubatures are the fastest general back-ends.** `:nestedquadgk` agrees
  with NUMINT3D to a few ``10^{-9}`` and is 120 to 770 times faster.
- **Derivatives by automatic differentiation cost no more than closed forms.**
  ForwardDiff through `hill_tensor` beats Echoes' closed-form derivative on the
  isotropic cases.
- **Aging viscoelasticity**: 8 to 37 times faster on 11 instants, and 2.6 to
  40 times on the 50 instants of that comparison script. The gain is largest where the result
  stays isotropic (the self-consistent schemes on spheres or on families averaged
  in orientation), and smallest, 2.6 to 4, where the result fills a dense operator or
  the cell mixes several families.

## Reproducing

The Julia scripts call the Echoes side through PythonCall, from Python modules
next to them. Install Echoes in a Python environment of your choice, which must
also have `sympy` (`pip install sympy`), activate it, then start Julia from the
same shell: `scripts/bench_echoes/echoes_python.jl`, included by every script
before PythonCall loads, takes the active `python3` (or the interpreter named by
`ECHOES_PYTHON`), checks that it imports `echoes` and `sympy`, and tells
PythonCall to use it and CondaPkg to manage nothing. The explicit alternative is
`JULIA_CONDAPKG_BACKEND=Null` and `JULIA_PYTHONCALL_EXE=<path to that python>`.
CondaPkg then touches nothing, so the numpy version Echoes was built against
(often numpy 1.x, `numpy < 2`) is kept; never let CondaPkg manage an environment
where Echoes is installed, or pin that numpy in its `CondaPkg.toml`. Details in
`scripts/bench_echoes/README.md`. From the root of the repository, alone on the
machine:

```bash
julia --project=scripts/bench_echoes scripts/bench_echoes/benchmark.jl
julia --project=scripts/bench_echoes scripts/bench_echoes/benchmark_schemes_speed.jl
```

They write `scripts/bench_echoes/figures/benchmark_kernels.json` and
`benchmark_schemes_speed.json`, which this page reads. The Echoes side runs on
its own as well, with the cases defined once in these modules:

```bash
python3 -I scripts/bench_echoes/kernels_echoes.py
python3 -I scripts/bench_echoes/schemes_speed_echoes.py
```

with `python3` the interpreter in which `import echoes` works.

Internal (Julia-only) regression benchmarking is separate: `scripts/bench/`
holds a suite with a history of entries per machine and a bitwise check of
the results, described in its own `README.md`.

## Where to go next

[Roadmap](@ref dev-roadmap) lists what remains to be implemented.
