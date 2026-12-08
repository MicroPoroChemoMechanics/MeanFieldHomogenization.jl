"""
    ExcenteredSpheres

Layered spheres whose interfaces do not share a center ([`ExcenteredSphere`](@ref)),
solved by series of solid harmonics about the successive centers.

- `geometry.jl`           : the type and its checks
- `conductivity.jl`       : the series solution in conduction
- `scheme_integration.jl` : the tensors the mean-field schemes read
"""
module ExcenteredSpheres

using LinearAlgebra
using StaticArrays: SMatrix, SVector
using TensND
using TensND: primal

import ..Core
using ..Core
import ..LayeredSpheres: AbstractInterface, PerfectInterface, interfaces_eltype, _iso_scalar, _cond_interface_T,
    layer_count, layer_modulus, layer_interface, layer_volume_fraction, outer_radius

include("geometry.jl")
include("conductivity.jl")
include("scheme_integration.jl")

export ExcenteredSphere, excentered_dipole, excentered_conduction_solve

end # module
