# Orientation Tensor

3D orientation tensor, which characterize data distribution using
eigenvalue method. See (Watson 1966, Scheidegger 1964).

## Usage

``` r
is.ortensor(object)

as.ortensor(object)

ortensor(x, ...)

# Default S3 method
ortensor(x, norm = TRUE, w = NULL, ...)

# S3 method for class 'spherical'
ortensor(x, norm = TRUE, w = NULL, ...)

# S3 method for class 'Pair'
ortensor(x, norm = TRUE, w = NULL, shift = TRUE, ...)
```

## Arguments

- object:

  square matrix

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- ...:

  arguments passed to methods

- norm:

  logical. Whether the tensor is divided by the sum of the weights (the
  default), so that its eigenvalues add up to 1.

- w:

  numeric. Optional non-negative weights, one for each observation.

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
z_i)\$\$ With weights \\w_i\\, each summand is multiplied by \\w_i\\,
and \\n\\ is \\\sum w_i\\. Observations with missing coordinates or
weights are ignored.

For `"Pair"` and `"Fault"` objects, the tensor is the difference between
the orientation tensors of the lines and of the poles (Lisle 1989). Its
eigenvalues range from -1 to 1. The shifted tensor \\(\mathbf{T} +
\mathbf{E}) / 3\\ has non-negative eigenvalues that add up to 1.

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
#>             [,1]        [,2]        [,3]
#> [1,]  0.12659337 -0.15732920 -0.06473092
#> [2,] -0.15732920  0.44011906  0.01590595
#> [3,] -0.06473092  0.01590595  0.43328757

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
