# Inertia Tensor

Inertia Tensor

## Usage

``` r
inertia_tensor(x, w = NULL)

# Default S3 method
inertia_tensor(x, w = NULL)

# S3 method for class 'spherical'
inertia_tensor(x, w = NULL)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, or a matrix
  with one observation in each row (not normalized to unit length).

- w:

  numeric. Optional non-negative weights, one for each observation.

## Value

3 x 3 matrix

## Details

\$\$\mathbf{I} = n\mathbf{E} - \sum\_{i=1}^{n} (x_i, y_i,
z_i)^\mathsf{T} (x_i, y_i, z_i)\$\$ with the unit vector \\(x_i, y_i,
z_i)\\ as a row vector. With weights, \\n\\ is the sum of the weights.
\\\mathbf{I}/n = \mathbf{E} - \mathbf{T}\\, where \\\mathbf{T}\\ is the
normalized orientation tensor (Bachmann et al. 2010, Eq. 13). Hence,
both tensors have the same eigenvectors.

## References

Bachmann, F., Hielscher, R., Jupp, P. E., Pantleon, W., Schaeben, H., &
Wegert, E. (2010). Inferential statistics of electron backscatter
diffraction data from within individual crystalline grains. Journal of
Applied Crystallography, 43(6), 1338–1355.
[doi:10.1107/S002188981003027X](https://doi.org/10.1107/S002188981003027X)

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
#> [1,] 88.234706 15.445033  6.697819
#> [2,] 15.445033 56.209932 -3.407982
#> [3,]  6.697819 -3.407982 55.555361
```
