# [Developer](@id dev-index)

These pages are for whoever extends or maintains the package: how its code is
organized, how a new inclusion, algorithm or scheme is added, how it is tested
and validated, and what keeps it fast. A user of the package does not need
them; the [Manual](@ref man-index) and the [Tutorials](@ref tut-index) cover
everything a calculation calls.

| Page | What it covers |
| :--- | :--- |
| [Architecture](@ref dev-architecture) | the abstraction hierarchy and the dispatch through which every inclusion reaches every scheme |
| [Adding a new inclusion](@ref dev-adding-inclusion) | the interface an inclusion provides, level by level |
| [Adding a new algorithm](@ref dev-adding-algorithm) | a new way of evaluating a Hill tensor or a crack tensor |
| [Adding a homogenization scheme](@ref dev-adding-scheme) | what a scheme implements and the pieces it reuses |
| [Testing conventions](@ref dev-testing-conventions) | how the test suite is run and laid out |
| [Cross-validation against Echoes](@ref dev-validation) | the comparisons with the C++ code the package is ported from |
| [Performance notes](@ref dev-performance-notes) | what keeps the hot paths fast, and how they are measured |
| [Performance vs Echoes](@ref dev-benchmarks) | the timings of the two codes on the same cases |
| [Roadmap](@ref dev-roadmap) | what is left to do |

The order above is that of the work: understand the architecture, extend it,
test the extension, then measure it.
