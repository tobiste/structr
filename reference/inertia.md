# Inertia Tensor

Inertia Tensor

## Usage

``` r
# S3 method for class 'spherical'
inertia_tensor(x, w = NULL)

inertia_tensor(x, w = NULL)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- w:

  numeric. weightings

## Value

3 x 3 matrix

## Details

\$\$\mathbf{I} = n - (x_i, y_i, z_i) \mathbf{T} (x_i, y_i,
z_i)^{\mathsf{T}}\$\$

## References

Fisher, N. I., Lewis, T., & Embleton, B. J. J. (1987). Statistical
Analysis of Spherical Data. Cambridge: Cambridge University Press.

## See also

[`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md)

## Examples

``` r
set.seed(20250411)
x <- rfb(100, mu = Line(120, 50), k = 1, A = diag(c(10, 0, 0)))
inertia_tensor(x)
#>           [,1]      [,2]      [,3]
#> [1,]  87.52715 114.96881 104.82002
#> [2,] 114.96881  59.99077  99.99774
#> [3,] 104.82002  99.99774  52.48208
```
