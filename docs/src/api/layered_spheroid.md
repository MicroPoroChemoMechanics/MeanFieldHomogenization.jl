# [API — LayeredSpheroid](@id api-layered-spheroid)

`layer_count`, `layer_modulus`, `layer_interface` and
`layer_volume_fraction` are shared generics extended from
`LayeredSpheres` — see [API — LayeredSphere](@ref api-layered-sphere)
for their docstrings; they apply unchanged to `LayeredSpheroid`.

So are the pointwise-field generics `layer_index`, `local_temperature`,
`local_gradient`, `local_flux` and the four `local_*_*_concentration` couplings: one
binding carries both inclusion families, and **all** their docstrings — the
sphere's methods and the spheroid's — are rendered together on that same
page.

```@docs
MeanFieldHomogenization.LayeredSpheroids
MeanFieldHomogenization.LayeredSpheroids.LayeredSpheroid
MeanFieldHomogenization.LayeredSpheroids.layered_spheroid_from_fractions
MeanFieldHomogenization.LayeredSpheroids.confocal_layer_radii
MeanFieldHomogenization.LayeredSpheroids.layer_q
MeanFieldHomogenization.LayeredSpheroids.layer_semiaxes
MeanFieldHomogenization.LayeredSpheroids.outer_semiaxes
MeanFieldHomogenization.LayeredSpheroids.spheroid_state_sequence
MeanFieldHomogenization.LayeredSpheroids.spheroid_ba_ratios
MeanFieldHomogenization.LayeredSpheroids.LayeredSpheroidTransportFields
MeanFieldHomogenization.LayeredSpheroids.coupling_matrices
MeanFieldHomogenization.LayeredSpheroids.legendre_odd
MeanFieldHomogenization.LayeredSpheroids.legendre_table
MeanFieldHomogenization.LayeredSpheroids.legendre_degrees
MeanFieldHomogenization.LayeredSpheroids.AxisymmetricCase
MeanFieldHomogenization.LayeredSpheroids.spheroid_elastic_coefficients
MeanFieldHomogenization.LayeredSpheroids.spheroid_core_strain
MeanFieldHomogenization.LayeredSpheroids.TransverseShearCase
MeanFieldHomogenization.LayeredSpheroids.LongitudinalShearCase
MeanFieldHomogenization.LayeredSpheroids.ModeGroup
MeanFieldHomogenization.LayeredSpheroids.PNMode
MeanFieldHomogenization.LayeredSpheroids.bb_letter
MeanFieldHomogenization.LayeredSpheroids.mode_fields
MeanFieldHomogenization.LayeredSpheroids.spheroid_strain_concentration
MeanFieldHomogenization.LayeredSpheroids.spheroid_layer_strain_concentration
```
