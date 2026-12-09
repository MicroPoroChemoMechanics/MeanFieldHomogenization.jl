# [API — ExcenteredSphere](@id api-excentered-sphere)

Nested spheres that do not share a center, solved by series of solid harmonics
about the successive centers: [Excentered sphere](@ref th-excentered-sphere)
for the method, [Layered inclusions](@ref man-layered) for the syntax. The
accessors `layer_count`, `layer_modulus`, `layer_interface`,
`layer_volume_fraction` and `outer_radius` are those of the
[layered sphere](@ref api-layered-sphere).

```@docs
MeanFieldHomogenization.ExcenteredSpheres
MeanFieldHomogenization.ExcenteredSpheres.ExcenteredSphere
MeanFieldHomogenization.ExcenteredSpheres.excentered_dipole
MeanFieldHomogenization.ExcenteredSpheres.excentered_conduction_solve
MeanFieldHomogenization.ExcenteredSpheres.excentered_strain_and_polarization
MeanFieldHomogenization.ExcenteredSpheres.excentered_elasticity_solve
```
