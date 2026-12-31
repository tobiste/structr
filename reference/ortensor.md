# Orientation Tensor

3D orientation tensor, which characterize data distribution using
eigenvalue method. See (Watson 1966, Scheidegger 1965).

## Usage

``` r
is.ortensor(object)

as.ortensor(object)

ortensor(x, norm, w, shift)

# S3 method for class 'Vec3'
ortensor(x, norm = TRUE, w = NULL, shift = NULL)

# S3 method for class 'Line'
ortensor(x, norm = TRUE, w = NULL, shift = NULL)

# S3 method for class 'Ray'
ortensor(x, norm = TRUE, w = NULL, shift = NULL)

# S3 method for class 'Plane'
ortensor(x, norm = TRUE, w = NULL, shift = NULL)

# S3 method for class 'Pair'
ortensor(x, norm = TRUE, w = NULL, shift = TRUE)
```

## Arguments

- object:

  3x3 matrix

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- norm:

  logical. Whether the tensor should be normalized or not.

- w:

  numeric. weightings

- shift:

  logical. Only for `"Pair"` objects: Tensor is by default shifted
  towards positive eigenvalues, so it could be used as Scheidegger
  orientation tensor for plotting. When original Lisle tensor is needed,
  set shift to `FALSE`.

## Value

`ortensor()` returns an object of class `"ortensor"`

`is.ortensor` returns `TRUE` if `x` is an `"ortensor"` object, and
`FALSE` otherwise.

`as.ortensor` coerces a 3x3 matrix into an `"ortensor"` object.

## Details

Let \\(x_1, y_1, z_1), \ldots, (x_n, y_n, z_n)\\ be a collection of unit
vectors or axes, and define the *orientation matrix* \$\$\mathbf{T} =
\frac{1}{n} \sum\_{i=1}^{n} (x_i, y_i, z_i)^\mathsf{T} (x_i, y_i,
z_i)\$\$

## References

Watson, G. S. (1966). The Statistics of Orientation Data. The Journal of
Geology, 74(5), 786–797.

Scheidegger, A. E. (1964). The tectonic stress and tectonic motion
direction in Europe and Western Asia as calculated from earthquake fault
plane solutions. Bulletin of the Seismological Society of America,
54(5A), 1519–1528.
[doi:10.1785/BSSA05405A1519](https://doi.org/10.1785/BSSA05405A1519)

Lisle, R. (1989). The Statistical Analysis of Orthogonal Orientation
Data. The Journal of Geology, 97(3), 360-364.

## See also

[`inertia_tensor()`](https://tobiste.github.io/structr/reference/inertia.md)

Other ortensor:
[`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md),
[`strain_shape`](https://tobiste.github.io/structr/reference/strain_shape.md)

## Examples

``` r
set.seed(20250411)
x <- rfb(100, mu = Line(120, 50), k = 1, A = diag(c(10, 0, 0)))
ortensor(x, w = runif(nrow(x)))
#> Orientation tensor
#>             [,1]         [,2]         [,3]
#> [1,]  0.14396378 -0.180158180 -0.043375087
#> [2,] -0.18015818  0.399951970  0.006745214
#> [3,] -0.04337509  0.006745214  0.456084251

test <- as.ortensor(diag(3))
is.ortensor(test)
#> [1] TRUE

# Orientation tensor for Pairs
ortensor(angelier1990$TYM)
#> Orientation tensor
#>             [,1]        [,2]        [,3]
#> [1,]  0.22328406  0.05742162 -0.01161287
#> [2,]  0.05742162  0.28321209 -0.02058194
#> [3,] -0.01161287 -0.02058194  0.49350384
```
