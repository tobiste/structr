# Density estimation

The methods of density estimation in a stereonet.

## Usage

``` r
exponential_kamb(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE)

linear_inverse_kamb(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE)

square_inverse_kamb(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE)

kamb_count(cos_dist, sigma = 3, n = length(cos_dist), axial = TRUE)

schmidt_count(cos_dist, sigma = NULL, n = length(cos_dist), axial = TRUE)
```

## Source

The Kamb and Schmidt functions are modified after the Python package
`mplstereonet` by J. Kington.

## Arguments

- cos_dist:

  numeric vector or matrix. Cosines of the angles between counting
  stations and data (absolute values for axes)

- sigma:

  numeric. Smoothing factor \\k\\: the expected count of a uniform
  distribution, in standard deviations. `3` in Kamb (1959).

- n:

  numeric. (Effective) sample size

- axial:

  logical. `TRUE` for axes (reference area is the hemisphere), `FALSE`
  for directed data (reference area is the sphere)

## Value

list

## Details

For the Kamb methods, the density is the (weighted) count in units of
its standard deviation \\s\\ under a uniform distribution. The counting
circle is chosen so that the expected count is \\k s\\ (Davis & Titus
2017, Section 3.5). Thus, **a uniform distribution has the density
`sigma`**, not 0. Higher values are denser than uniform.

`exponential_kamb()`: exponential smoothing. Identical to a von
Mises-Fisher kernel with the concentration \\2 (1 + n / k^2)\\ for axes
and \\1 + n / k^2\\ for directed data.

`linear_inverse_kamb()`, `square_inverse_kamb()`: weights decrease from
the center to the edge of the counting circle, linearly or squared.

`kamb_count()`: no smoothing. The area of the counting circle is the
fraction \\k^2 / (n + k^2)\\ of the hemisphere (of the sphere for
directed data).

`schmidt_count()`: counts within 1% of this area. Units are multiples of
the uniform density, i.e. percent of the data per 1% area.

## References

Davis, J. R., & Titus, S. J. (2017). Modern methods of analysis for
three-dimensional orientational data. Journal of Structural Geology, 96,
65-89.
[doi:10.1016/j.jsg.2017.01.002](https://doi.org/10.1016/j.jsg.2017.01.002)

Kamb, W. B. (1959). Ice petrofabric observations from Blue Glacier,
Washington, in relation to theory and experiment. Journal of Geophysical
Research, 64(11), 1891-1909.
[doi:10.1029/JZ064i011p01891](https://doi.org/10.1029/JZ064i011p01891)

Vollmer, F. W. (1995). C program for automatic contouring of spherical
orientation data using a modified Kamb method. Computers & Geosciences,
21(1), 31-49.

## See also

Other density:
[`density`](https://tobiste.github.io/structr/reference/density.md),
[`stereo_contour`](https://tobiste.github.io/structr/reference/stereo_contour.md)
