# =============================================================================
#  bench_suite.jl: MeanFieldHomogenization's benchmark suite, against itself.
#
#  From the root of the package (instantiate once first):
#
#    julia --project=scripts/bench -e 'using Pkg; Pkg.instantiate()'
#    JULIA_NUM_THREADS=1 julia --heap-size-hint=1G --project=scripts/bench scripts/bench/bench_suite.jl --record
#    JULIA_NUM_THREADS=1 julia --heap-size-hint=1G --project=scripts/bench scripts/bench/bench_suite.jl --quick --filter=cracks
#    julia --project=scripts/bench scripts/bench/bench_suite.jl --verify-only
#
#  Times are taken under `--heap-size-hint=1G`, which the suite checks: see
#  `timed_under_heap_hint` below.
#
#  The harness and the command line are those of TensND's own suite
#  (`TensND.jl/benchmark/harness.jl`, `cli.jl`), loaded from the TensND this
#  environment resolves; README.md gives the levels, the history and the options.
# =============================================================================

using MeanFieldHomogenization
using TensND
using LinearAlgebra
using Random
using StaticArrays
import ForwardDiff as FD
# The weak dependencies whose extensions the `:decuhr` and NonlinearSolve cases
# need.
import DECUHR, Integrals
import NonlinearSolve

const TENSND_BENCHMARK = joinpath(pkgdir(TensND), "benchmark")
include(joinpath(TENSND_BENCHMARK, "harness.jl"))
include(joinpath(TENSND_BENCHMARK, "cli.jl"))

const MFH = MeanFieldHomogenization
const MFHC = MFH.Core

# The counters of the integrand evaluations (`src/Core/counters.jl`): a change
# that evaluates fewer quadrature nodes is a change of behavior, shown apart
# from the times.
WORK[] = WorkChannel(;
    reset = MFHC.reset_counters!, counting = MFHC.with_integrand_counting,
    read = MFHC.read_counters, off = () -> !MFHC.COUNT_INTEGRAND[],
)

include("fixtures.jl")
include("cases_kernels.jl")
include("cases_schemes.jl")
include("cases_inclusions.jl")
include("cases_assemblies.jl")
include("cases_cracks.jl")
include("cases_laws.jl")
include("cases_alv.jl")
include("cases_common.jl")

# A case that allocates is timed in the allocation regime of its process. Under
# a large heap target the collector runs rarely and each call writes to pages
# it has not touched yet: the Mori-Tanaka cases (1 KiB per call) were measured
# at 0.9 µs or at 1.1 to 1.4 µs on the same sources, and at the slow values with
# the collector off. One fixed target for every timed run removes that regime
# from the comparison.
const HEAP_HINT = UInt64(1) << 30

function timed_under_heap_hint(argv)
    untimed = ("--verify-only", "--list", "--history", "--diff")
    (any(in(untimed), argv) || any(startswith("--profile"), argv)) && return true
    Base.JLOptions().heap_size_hint == HEAP_HINT && return true
    println(stderr, "times are taken under one heap target: launch julia with --heap-size-hint=1G")
    return false
end

timed_under_heap_hint(ARGS) || exit(3)

exit(
    bench_main(
        ARGS; package = MeanFieldHomogenization, root = @__DIR__,
        tracked = ["TensND", "ForwardDiff", "StaticArrays", "QuadGK", "Tensors", "DECUHR", "NonlinearSolve"],
    )
)
