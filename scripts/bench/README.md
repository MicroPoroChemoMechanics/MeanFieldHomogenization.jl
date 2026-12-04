# Benchmark of MeanFieldHomogenization against itself

This folder measures the package against its own previous states: the results
of a set of cases, their times, their allocations and the work they do,
recorded per machine and compared from one commit to the next.

```bash
julia --project=scripts/bench -e 'using Pkg; Pkg.instantiate()'      # once
```

The harness and the command line are those of TensND's suite
(`TensND.jl/benchmark/harness.jl` and `cli.jl`, loaded from the TensND this
environment resolves); its `README.md` describes the channels, the spread of a
case, the history and the machine sheet. What follows is specific to this
package.

## Three levels

| Command | What it checks |
|---|---|
| `bench_suite.jl --verify-only` | every result, bit for bit, against the reference |
| `bench_suite.jl --quick --filter=cracks` | the selected groups and the control cases |
| `bench_suite.jl` | every case |

```bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --heap-size-hint=1G --project=scripts/bench scripts/bench/bench_suite.jl --quick --filter=schemes,alv
julia --project=scripts/bench scripts/bench/bench_suite.jl --history
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --heap-size-hint=1G --project=scripts/bench scripts/bench/bench_suite.jl --record
julia --project=scripts/bench scripts/bench/bench_suite.jl --profile=kernels/hill.residues.tri.321
```

Times are measured alone on the machine, with one thread. The reference is the
latest entry of `history/<machine>/` recorded on the same machine sheet.

## The heap target of a timed run

A timed run is launched with `--heap-size-hint=1G`, and the suite refuses to
time without it. A case that allocates is timed in the allocation regime of its
process: under a large heap target the collector runs rarely, and each call
writes to pages it has not touched yet. The same sources then give two times.

| Case | Collector recycling | Collector rare or off |
|---|---|---|
| `schemes/mt.iso2.sphere` (1.08 KiB per call) | 0.90 µs | 1.08 to 1.43 µs |
| `cracks/arc.rice.K` (5.16 KiB per call) | 5.5 µs | 7.5 µs |

Which regime a process falls in depends on what it allocated before, not on the
sources under test. One fixed target puts every timed run in the first one.

## The work channel

Besides the result, the time and the allocations, a case records the counters
of `src/Core/counters.jl` (evaluations of the integrands, calls of the Hill and
crack kernels), read around a separate call with counting on. A change that
evaluates fewer quadrature nodes changes the behavior and the accuracy: it is
not a gain of speed, and the comparison prints it apart (`[nodes 1200→900]`).
The counters are off during the timed calls, which the harness asserts.

The allocations are measured on the call as written, in a loop of `@allocated`
after warm-up, with their minimum and their maximum: a maximum above the
minimum points to a type instability, and a single measure in a fresh process
can report the opposite of the truth for a closure that boxes a capture.

## Cases

| File | Group | Content |
|---|---|---|
| `cases_kernels.jl` | `kernels`, `control` | Hill and crack opening tensors by each algorithm, their derivatives |
| `cases_schemes.jl` | `schemes`, `sens`, `control` | the schemes on reference cells, sensitivities by ForwardDiff |
| `cases_inclusions.jl` | `inclusions` | layered spheres, spheroids and cylinders, Gaussian approximation, plane problems |
| `cases_assemblies.jl` | `assemblies` | equivalent inclusion method, cluster model, multipole expansion |
| `cases_cracks.jl` | `cracks` | Rice's integration, plane cracks of any contour, cracks of the plane, conductive cracks, fracture quantities |
| `cases_laws.jl` | `laws` | one step of a material law, laminates, concentration tensors |
| `cases_alv.jl` | `alv`, `control` | aging linear viscoelasticity |
| `cases_common.jl` | `common` | the calls of a first script: constructors, Hill tensors, Mori-Tanaka |
| `fixtures.jl` | | stiffnesses and cells shared by the cases |

The cases of the tensor algebra alone are in TensND's suite.

## Other scripts

| File | Content |
|---|---|
| `ttfx.jl` | load time and first call of each common path, in fresh processes |
| `hill_cache_sweep.jl` | a sweep of fractions with and without a `HillCache` |
| `bench_alv.jl`, `bench_sc_solvers.jl` | quick looks at the viscoelastic kernels and at the self-consistent solvers |
| `DIAGNOSTIC.md` | the log of the first optimization campaign |

Exit code of `bench_suite.jl`: 0, 1 when a result differs from the reference, 2
when a control case has moved, 3 when the command is not understood.
