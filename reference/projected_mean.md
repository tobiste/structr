# Projected Mean

The mean based on the largest eigenvalue of the orientation tensor.

## Usage

``` r
projected_mean(x, ...)

# Default S3 method
projected_mean(x, ...)

# S3 method for class 'Vec3'
projected_mean(x, w = NULL, ...)

# S3 method for class 'Ray'
projected_mean(x, w = NULL, ...)

# S3 method for class 'Line'
projected_mean(x, w = NULL, ...)

# S3 method for class 'Plane'
projected_mean(x, w = NULL, ...)

# S3 method for class 'Pair'
projected_mean(x, w = NULL, group = NULL, ...)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`

- ...:

  additional arguments passed to
  [`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md).
  Ignored for `"Pair"` and `"Fault"` objects.

- w:

  numeric. Optional weights, one for each observation.

- group:

  Symmetry group of `x`, as in
  [`geodesic_mean_pair()`](https://tobiste.github.io/structr/reference/mean-pair.md).
  By default, `"line_in_plane"` for `"Pair"` and `"ray_in_plane"` for
  `"Fault"` objects.

## Value

`"Vec3"`, `"Ray"`, `"Pair"`, and `"Fault"` objects give an object of the
same class. `"Line"` and `"Plane"` objects give a `"Line"` (for planes,
the mean pole).

## Details

**Lines and planes:** the eigenvector with the largest eigenvalue of the
3 x 3 orientation tensor, also called *principal axis*.

**Vectors and rays:** the same axis, pointing to the side of the
resultant vector. (The sign of an eigenvector is arbitrary.)

**Pairs and faults:** each observation is a rotation, given by a unit
quaternion \\\mathbf{q}\_i\\. The mean is the rotation that belongs to
the largest eigenvalue of the 4 x 4 tensor \$\$\mathbf{T} = \frac{1}{n}
\sum\_{i=1}^{n} \mathbf{q}\_i \mathbf{q}\_i^\mathsf{T}\$\$ (Davis and
Titus, 2017, Section 4.3). A pair corresponds to four rotations and a
fault to two. The equivalent rotations closest to the mean are found
iteratively (Bachmann et al., 2010, Section 2.3), starting from up to 50
of the observations.

Faults are described by the pole of the plane and the vorticity vector
of the slip, instead of the slip vector (Davis and Titus, 2017, Section
2.3). Thus, steep faults that dip in opposite directions are averaged
correctly.

## References

Bachmann, F., Hielscher, R., Jupp, P. E., Pantleon, W., Schaeben, H., &
Wegert, E. (2010). Inferential statistics of electron backscatter
diffraction data from within individual crystalline grains. Journal of
Applied Crystallography, 43(6), 1338–1355.
[doi:10.1107/S002188981003027X](https://doi.org/10.1107/S002188981003027X)

Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis for
three-dimensional orientational data. Journal of Structural Geology, 96,
65–89.
[doi:10.1016/j.jsg.2017.01.002](https://doi.org/10.1016/j.jsg.2017.01.002)

## See also

[`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md)
for eigenvalues of orientation tensor,
[`sph_mean()`](https://tobiste.github.io/structr/reference/stats.md) for
arithmetic mean,
[`geodesic_mean()`](https://tobiste.github.io/structr/reference/geodesic-mean.md)
for geodesic mean.

## Examples

``` r
projected_mean(example_lines, w = runif(nrow(example_lines)))
#> Line object (n = 1):
#>  azimuth   plunge 
#> 68.73857 15.64100 
projected_mean(Ray(example_lines))
#> Ray object (n = 1):
#>  azimuth   plunge 
#> 69.09796 14.82125 

# Pairs and faults
projected_mean(Pair(strabo_prj$planar, strabo_prj$linear))
#> Pair object (n = 1):
#> dip_direction           dip       azimuth        plunge 
#>    334.822388     84.928193     64.139700      7.646217 
projected_mean(angelier1990$TYM)
#> Fault object (n = 1):
#> dip_direction           dip       azimuth        plunge         sense 
#>    326.595202     88.948172     56.463247      7.149729     -1.000000 
```
