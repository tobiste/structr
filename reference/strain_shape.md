# Principal Stretches, Strain and Shape Parameters based on the Orientation Tensor

Principal Stretches, Strain and Shape Parameters based on the
Orientation Tensor

## Usage

``` r
principal_stretch(x, ...)

# Default S3 method
principal_stretch(x, ...)

# S3 method for class 'spherical'
principal_stretch(x, ...)

# S3 method for class 'defgrad'
principal_stretch(x, ...)

principal_strain(x, ...)

shape_params(x, ...)

# Default S3 method
shape_params(x, ...)

# S3 method for class 'spherical'
shape_params(x, ...)

# S3 method for class 'ellipsoid'
shape_params(x, ...)

# S3 method for class 'defgrad'
shape_params(x, ...)
```

## Arguments

- x:

  object of class `"ortensor"`, `"ellipsoid"`, `"defgrad"`, or `"Vec3"`,
  `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or `"Fault"` where the rows
  are the observations and the columns are the coordinates.

- ...:

  optional parameters passed to
  [`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md)

## Value

`principal_stretch()` and `principal_strain()` return a numeric vector
in decreasing order, `shape_params()` a list.

## Details

The principal stretches are the square roots of the eigenvalues of the
tensor. For a deformation gradient (`"defgrad"`), they are those of its
strain ellipsoid. Pairs and faults need the shifted tensor (the default,
see
[`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md)).

`shape_params()` returns a list with:

- `stretch_ratios`:

  ratios of the principal stretches

- `strain_ratios`:

  natural logarithms of the stretch ratios

- `Flinn`:

  strain symmetry `k` and intensity `d`, see
  [`flinn()`](https://tobiste.github.io/structr/reference/ellipsoid-params.md)

- `Ramsay`:

  strain intensity and symmetry (Ramsay, 1983)

- `Woodcock`:

  Strength \\\ln(S_1/S_3)\\ and shape \\\ln(S_1/S_2)/\ln(S_2/S_3)\\
  (Woodcock, 1977). \\S_i\\ are the eigenvalues of the orientation
  tensor, as in
  [`vollmer()`](https://tobiste.github.io/structr/reference/vollmer.md)
  and
  [`woodcock_plot()`](https://tobiste.github.io/structr/reference/woodcock_plot.md),
  but the principal stretches of an `"ellipsoid"`

- `Watterson_intensity`:

  strain intensity (Watterson, 1968)

- `Lisle_intensity`:

  Intensity index (Lisle, 1985), from 0 to 5, calculated from the
  eigenvalues divided by their sum

- `Nadai`:

  natural octahedral unit strain and shear (Nadai, 1963)

- `Lode`:

  Lode parameter (Lode, 1926)

- `kind`:

  Descriptive type of ellipsoid: `"O"` - isotropic, `"L"` - L-tectonite
  (Lode parameter below -0.75), `"LLS"` - L \> S tectonite (below
  -0.15), `"LS"` - LS-tectonite, `"SSL"` - S \> L tectonite (above
  0.15), `"S"` - S-tectonite (above 0.75)

- `MAD`:

  maximum angular deviation in degrees (Kirschvink, 1980), of the line
  for clusters, and of the plane for girdles

- `Jelinek`:

  Jelinek (1981)'s \\P_j\\ fabric intensity parameter

## References

Flinn, Derek.(1963): "On the statistical analysis of fabric diagrams."
Geological Journal 3.2: 247-253.

Jelinek, Vit. "Characterization of the magnetic fabric of rocks."
Tectonophysics 79.3-4 (1981): T63-T67.

Kirschvink, J. (1980): The least-squares line and plane and the analysis
of palaeomagnetic data. Geophysical Journal International, 62(3),
699-718.

Lisle, Richard J. (1985): "The use of the orientation tensor for the
description and statistical testing of fabrics." Journal of Structural
Geology 7.1: 115-117.

Lode, Walter (1926): "Versuche über den Einfluß der mittleren
Hauptspannung auf das Fließen der Metalle Eisen, Kupfer und Nickel“
(*"Experiments on the influence of the mean principal stress on the flow
of the metals iron, copper and nickel"*\], Zeitschrift für Physik, vol.
36 (November), pp. 913–939, DOI: 10.1007/BF01400222

Mardia, Kantilal Varichand. (1975): "Statistics of directional data."
Journal of the Royal Statistical Society Series B: Statistical
Methodology 37.3: 349-371.

Nadai, A., and Hodge, P. G., Jr. (1963): "Theory of Flow and Fracture of
Solids, vol. II." ASME. J. Appl. Mech. December 1963; 30(4): 640.
https://doi.org/10.1115/1.3636654

Ramsay, John G. (1967): "Folding and fracturing of rocks." Mc Graw Hill
Book Company 568.

Vollmer, Frederick W. (1990): "An application of eigenvalue methods to
structural domain analysis." Geological Society of America Bulletin
102.6: 786-791.

Vollmer, Frederick W. (2020): "Representing Progressive Fabric Paths on
a Triangular Plot Using a Fabric Density Index and Crystal Axes
Eigenvector Barycenters." Geological Society of America Abstracts. Vol.
52.

Watterson, Juan. (1968): "Homogeneous deformation of the gneisses of
Vesterland, south-west Greenland". No. 78. CA Reitzel.

Woodcock, N. H. (1977): "Specification of fabric shapes using an
eigenvalue method." Geological Society of America Bulletin 88.9:
1231-1236.

## See also

[`vollmer()`](https://tobiste.github.io/structr/reference/vollmer.md)
for Vollmer 1990 shape parameters of the orientation tensor.
[`ellipsoid()`](https://tobiste.github.io/structr/reference/ellipsoid-class.md)
class

More details on shape parameters:
[`lode()`](https://tobiste.github.io/structr/reference/ellipsoid-params.md),
[`nadai()`](https://tobiste.github.io/structr/reference/ellipsoid-params.md),
[`jelinek()`](https://tobiste.github.io/structr/reference/ellipsoid-params.md),
[`flinn()`](https://tobiste.github.io/structr/reference/ellipsoid-params.md).
Details on eigenvectors from orientation tensors:
[`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md).

Other ortensor:
[`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md),
[`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md)

## Examples

``` r
set.seed(1)
mu <- Line(120, 50)
x <- rvmf(100, mu = mu, k = 20)
principal_stretch(x)
#>        S1        S2        S3 
#> 0.9525909 0.2177937 0.2124533 
principal_strain(x)
#>         e1         e2         e3 
#> -0.0485697 -1.5242070 -1.5490332 
shape_params(x)
#> $stretch_ratios
#>      Rxy      Ryz      Rxz 
#> 4.373822 1.025137 4.483767 
#> 
#> $strain_ratios
#>        e12        e13        e23 
#> 1.47563730 1.50046345 0.02482616 
#> 
#> $Flinn
#> $Flinn$k
#> [1] 134.218
#> 
#> $Flinn$d
#> [1] 3.373916
#> 
#> 
#> $Ramsay
#> intensity  symmetry 
#>  2.178122 59.438813 
#> 
#> $Woodcock
#>  strength     shape 
#>  3.000927 59.438813 
#> 
#> $Watterson_intensity
#> [1] 4.398959
#> 
#> $Lisle_intensity
#> [1] 3.707867
#> 
#> $Nadai
#>     goct     eoct 
#> 1.403094 1.215115 
#> 
#> $Lode
#> [1] -0.9669087
#> 
#> $kind
#> [1] "L"
#> 
#> $MAD
#> [1] 17.71329
#> 
#> $Jelinek
#> [1] 5.575778
#> 
```
