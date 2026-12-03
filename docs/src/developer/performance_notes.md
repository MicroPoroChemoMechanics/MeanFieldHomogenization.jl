# [Performance notes](@id dev-performance-notes)

!!! info "Before this page"
    [Adding a new algorithm](@ref dev-adding-algorithm), for the dispatch
    between the `Analytical`, `Residue` and cubature paths compared below.

This page describes what keeps the hot paths of the package fast, how their
cost is measured, and which path dominates a computation.

## What the hot paths do

- Small-matrix helpers (TensND's [`inv3`](@extref TensND TensND.inv3), [`acoustic_components`](@extref TensND TensND.acoustic_components) and [`sym3_inv`](@extref TensND TensND.sym3_inv);
  `_sym3_inv_acoustic` in `src/Elasticity/hill_3d_aniso_nestedquadgk.jl`,
  `_A_and_Tn` / `_phi_cache` / `_qnn_pair_components` in
  `src/Core/green_helpers.jl`) are **pure functions returning `StaticArrays`**,
  and invert ``3\times 3`` matrices in closed form rather than through an LU
  factorization. They run once per quadrature node, so allocation there
  dominates everything else: keep new helpers on this path allocation-free and
  non-mutating.
- The Hill-tensor builders return the **most specific** TensND type they can —
  [`TensISO`](@extref TensND TensND.TensISO), `TensTI{4}`, [`TensOrtho`](@extref TensND TensND.TensOrtho) rather than a generic `Tens`. This is not
  cosmetic: the specificity propagates into the homogenization schemes, where it
  removes redundant symmetry checks and lets the structured storage classes take
  over. Returning a generic tensor from a new builder silently deoptimizes every
  scheme downstream.
- `ForwardDiff.Dual` propagates through the nested `QuadGK` paths. `Residue`
  locates the roots of the acoustic polynomial in `Float64` (the eigenvalues of
  a companion matrix, by LAPACK) on the values of its coefficients and never
  differentiates them; the derivatives come from residue sums over the same
  roots ([Derivatives of the residue sums](@ref th-hill-residue-derivatives)).
  `:auto` selects `NestedQuadGK` on an anisotropic matrix.

## Measuring

- `scripts/bench_echoes/` — timings against Echoes:
  [Performance vs Echoes](@ref dev-benchmarks); accuracy:
  [Cross-validation](@ref dev-validation).
- `scripts/bench/` — Julia-only regression suite: 112 cases, a history of
  entries per machine, bitwise check of the results (its `README.md`).

!!! warning "The Echoes benchmark needs its extension imports"
    `scripts/bench_echoes/benchmark.jl` exercises `jl_method = :decuhr`, which
    lives in a package extension. Without `import DECUHR, Integrals` in scope
    the run dies with *"the `:decuhr` backend requires the DECUHR extension"* —
    even though both packages are in that environment's Manifest. Same
    requirement as `test/runtests.jl`.

## A pitfall worth knowing: closure boxing

Extracting a few scalars into a local variable used inside a nested closure —
the usual "hoist it out of the loop" reflex — can **increase** allocations in
this codebase rather than reduce them. Julia may box a local captured by an inner
closure when it cannot prove the binding is never reassigned, and the box is a
heap allocation per call.

The reliable fix is to extract the inner computation into a **top-level
function** taking the scalars as arguments, instead of hoisting them into a
closure's captured scope.

The practical consequence for anyone optimizing here: **do not trust a single
measurement**. Cross-check with more than one method — `@allocated` on a warmed
call, `@benchmark` from BenchmarkTools, and a before/after diff on a realistic
workload — because the effect is counter-intuitive and easy to attribute to the
wrong change.

## Fast paths of the shapes and the self-consistent schemes

Two paths would run far slower than the arithmetic they perform if left to run-time lookups, allocations and dispatches: building a shape whose semi-axes have to be sorted, and the step of a self-consistent iteration. Both are written so that these decisions are taken at compile time.

Timings on one thread (minimum of the samples), with the RVE or the shape built inside the timed call as a user builds it:

| Case of `scripts/bench` | Time |
| :--- | ---: |
| `common/ctor.spheroid5`: `Spheroid(5.0)` | 0.45 µs |
| `common/hill.spheroid5.iso`: its Hill tensor, isotropic matrix | 0.57 µs |
| `common/hill.ellipsoid.iso`: triaxial ellipsoid, isotropic matrix | 0.38 µs |
| `common/rve.build`: a two-phase RVE | 0.46 µs |
| `common/mt.spheres`: Mori–Tanaka, spheres | 1.44 µs |
| `common/mt.spheroids5`: Mori–Tanaka, isotropic spheroids | 2.38 µs |
| `common/asc.spheres`: asymmetric self-consistent, spheres | 5.7 µs |
| `common/asc.spheroids5`: the same, isotropic spheroids | 8.6 µs |
| `schemes/sc.porous.sphere.phi30`: self-consistent, porous, spheres | 20.9 µs |

```julia
julia --project=scripts/bench scripts/bench/bench_suite.jl --filter=common
```

The anisotropic cubatures (`common/hill.ellipsoid.ortho`, the crack cases) cost the integration itself, which these techniques do not touch.

### Building a shape

`Ellipsoid(a, b, c)` stores its semi-axes in decreasing order and permutes the vectors of its basis to match, so a prolate `Spheroid(5.0)`, declared with its axis along ``\underline{e}_3``, is built on a permuted basis.

- The order of the semi-axes is given by `Core._descending_order`, an insertion sort on the tuple, which keeps ties in order and allocates nothing.
- The permuted basis is a [`RotatedBasis`](@extref TensND TensND.RotatedBasis) built by TensND with its dimension as a type parameter, without re-checking the orthogonality of an orthonormal basis.
- The type of the shape's basis is a union of the canonical and the rotated basis of dimension 3, which inference handles without a dynamic dispatch.

### A self-consistent iteration

[`SelfConsistent`](@ref) and [`AsymmetricSelfConsistent`](@ref) solve a fixed point whose step is a sum over the phases of their dilute concentration tensors in the current estimate. Everything the step reads of the RVE except that estimate is the same at every iteration.

- The step reads a view of each phase (`Schemes._PhaseView`), gathered once per solve by `Schemes._phase_views`, instead of the list of phase names and the dictionaries holding `Any` of the RVE.
- The concentration kernel is called statically in an isotropic reference, and dynamically otherwise (see below).
- The solver loop specializes on the views, behind one function barrier (`Schemes._solve_sc_on`).
- Conductivity and stiffness share one step per scheme form; `_compose` is the contraction of the order.

!!! warning "Compiled once per kind of RVE"
    Up to eight phases, the views go in a tuple, so that the step compiles for the shapes and properties of that RVE. The first estimate of a new kind of RVE therefore costs a compilation, which later ones reuse. Beyond eight phases (a discretized distribution of orientations) the views stay a vector, so that one method serves every length.

!!! warning "Why the kernel is called dynamically in an anisotropic reference"
    A fully inferable step lets inference reach down through the concentration kernel, the anisotropic Hill cubature included. With a crack family next to an inclusion, the second step has a generic anisotropic reference, and inferring that step takes more than 4.8 GB, against 1.6 GB for the same kernel compiled on its own. In a reference that is not isotropic, the kernel is therefore called through an inference barrier; its cost there, a cubature, dwarfs that of the dispatch. In an isotropic reference, the common case, the call is static and the step allocates nothing for the phases. In an anisotropic reference the dynamic call boxes its result.

### The solver is a damped Picard iteration

!!! info "Newton is not the default"
    [`NewtonDefault`](@ref) converges in fewer iterations, but each of them computes a Jacobian by automatic differentiation. On the asymmetric self-consistent cases above it is slower than the default damped Picard iteration ([`AndersonDefault`](@ref)) (23 against 20 µs), and the default is the solver that runs every case of the tests, tutorials and applications, the bifurcation of a porous medium at percolation included.

## Cracks in the schemes: avoiding redundant symmetry checks

A Mori–Tanaka step with a penny crack in an isotropic matrix would spend most of its time checking symmetries it already has, if the crack compliance ``\mathbb{H} = k\,\underline{n}\stackrel{s}{\otimes}\boldsymbol{B}\stackrel{s}{\otimes}\underline{n}`` were formed as a product of components, through an array of 81 entries, and checked at run time for the minor symmetries before being stored. Two choices avoid them:

- ``\mathbb{H}`` is read off the out-of-plane block of ``\boldsymbol{B}`` in the frame of the crack ([`compliance_op_block`](@extref TensND TensND.compliance_op_block)), whose Kelvin–Mandel matrix it is, and stored directly with its symmetries;
- TensND keeps that storage through the sum, the difference and the double contraction with an isotropic tensor, and through the negation.

Timings on one thread (minimum of the samples):

| Case of `scripts/bench` | Time, allocation |
| :--- | ---: |
| `schemes/mt.crack.penny`: Mori–Tanaka, penny crack, isotropic matrix | 1.45 µs, 3.6 kB |
| `schemes/mt.crack.penny.tri`: the same, triclinic matrix | 302 µs, 58 kB |

```julia
julia --project=scripts/bench scripts/bench/bench_suite.jl --filter=mt.crack
```

With a triclinic matrix the opening displacement tensor, an integral over the crack front, is what remains of the cost.

## Starting a session

A new session incurs three costs before its first result: precompiling the package (once per installation or change), loading it, and compiling each path at its first call. Measured in fresh processes (median of three):

| | Time |
| :--- | ---: |
| `using MeanFieldHomogenization` | 2.05 s |
| first Hill tensor, ellipsoid in an orthotropic matrix | 3.1 s |

```julia
julia --project=scripts/bench scripts/bench/ttfx.jl --runs=3
```

TensND does not load PythonCall, the bridge to Python of SymPy, in sessions that write no SymPy symbol, which keeps the load short. The first anisotropic Hill tensor compiles QuadGK twice, where it would compile it four times with a second instance of each integral for the work counters of the benchmark and a second outer integral for the breakpoints of a very flat ellipsoid: the integrand of the counters reads their flag at each node, and the breakpoint variant sits behind an inference barrier, compiled when a flat ellipsoid comes.

A precompile workload was measured and not kept: compiling the first calls into the package image removes them (0.005 s for the anisotropic Hill tensor) but adds 31 s to every precompilation of the package, and moves the run time of a few microsecond kernels by up to 5 % either way.

## Where the cost actually is

Rough ordering, useful for deciding what to optimize:

| Path | Cost |
| :--- | :--- |
| `Analytical` (isotropic, conduction, coaxial TI) | ``O(1)``, no quadrature |
| `Residue` (3-D anisotropic, `:residues` only) | ~2.4 ms on a triaxial ellipsoid in a triclinic matrix; one eigenvalue solve and a residue sum per node of a 1-D quadrature. A first derivative by `ForwardDiff` takes about three times the value (~7 ms), the ratio it has through `NestedQuadGK` (~0.8 ms to ~2.8 ms): the poles are doubled, not found again. Cases `kernels/hill.residues.tri.321`, `kernels/hill.dual.residues.tri` and `kernels/hill.dual.nqgk.tri` of `scripts/bench/bench_suite.jl` |
| `NestedQuadGK` / `DECUHR` (3-D anisotropic; `:auto` is `NestedQuadGK`) | ~1 ms / ~4 ms on a triaxial ellipsoid in a triclinic matrix ([Performance vs Echoes](@ref dev-benchmarks)); adaptive cubature, AD-safe, robust everywhere; `NestedQuadGK` is also the more accurate, ~1e-13 against 1e-11 to 1e-8 at the default tolerances |
| ALV (aging linear Volterra) | dominates everything: operators are ``(B n)\times(B n)`` block-triangular matrices, so cost grows with the *square* of the time-grid length. [`VolterraOperator`](@ref) stores an operator by the blocks of its symmetry class precisely to cut the storage and the Volterra algebra from ``36n^2`` down to ``2n^2``–``12n^2``; see [Aging linear Volterra behavior](@ref th-viscoelasticity). |
| Spheroid coupling matrices | quadrature backend is `Float64` and converges to machine precision; the `:series` BigFloat backend is a reference solution, orders of magnitude slower, and should never be a default |

## Where to go next

[Performance vs Echoes](@ref dev-benchmarks) gives the measured timings of
these paths against the C++ reference.
