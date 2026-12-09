"""
    ExcenteredSpheres

Layered spheres whose interfaces do not share a center ([`ExcenteredSphere`](@ref)),
solved by series of solid harmonics about the successive centers.

- `geometry.jl`           : the type and its checks
- `conductivity.jl`       : the series solution in conduction
- `elasticity.jl`         : the series solution in elasticity
- `scheme_integration.jl` : the tensors the mean-field schemes read
"""
module ExcenteredSpheres

using LinearAlgebra
import QuadGK
using StaticArrays: SMatrix, SVector
using TensND
using TensND: primal

import ..Core
using ..Core
import ..LayeredSpheres: AbstractInterface, PerfectInterface, interfaces_eltype, _iso_scalar, _cond_interface_T,
    layer_count, layer_modulus, layer_interface, layer_volume_fraction, outer_radius,
    _lame_poisson, _lame_state, _lame_state0, _lame_interface_T, _bulk_interface_T
import ..Assemblies: _mem_eindex, _mem_eblock, _mem_sent, _mem_received, _mem_remote_strain!, _mem_dipole_polarization

include("geometry.jl")
include("conductivity.jl")
include("elasticity.jl")
include("scheme_integration.jl")

export ExcenteredSphere, excentered_dipole, excentered_conduction_solve
export excentered_elasticity_solve, excentered_strain_and_polarization

end # module
