# Maximum Likelihood Estimation of the Watson Distribution Parameters.

MLE parameters describing a Watson distribution for isotropic axial
vectors. From Mardia and Jupp (2000, Section 10.3.2).

## Usage

``` r
watson_MLE(x, shape = NULL)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates. All are
  treated as axes.

- shape:

  `NULL` or character, either 'bipolar' or 'girdle'. If `NULL`, then the
  shape with the larger likelihood is chosen.

## Value

A list with members

- `muHat`:

  a line, the MLE of the mean (identical to
  [`projected_mean()`](https://tobiste.github.io/structr/reference/projected_mean.md)
  if x has a bipolar shape), or the pole of the girdle. Same class as
  `x`.

- `kappaHat`:

  a real number, the MLE of the concentration. Negative for a girdle.

- `shape`:

  character, either `'bipolar'` or `'girdle'`,

- `d3`:

  a positive real number, the D3 from which `kappaHat` was computed, and

- `eigenvalues`:

  the eigenvalues of the \\\bar{T}\\ matrix (orientation tensor), in
  descending order (see
  [`ot_eigen()`](https://tobiste.github.io/structr/reference/ot_eigen.md)).

## Details

The density is proportional to \\\exp(\kappa (\mu^T x)^2)\\.
\\\hat{\kappa}\\ is the exact solution of \\E\[(\hat{\mu}^T x)^2\] =
d_3\\, where \\d_3\\ is the largest (bipolar) or the smallest (girdle)
eigenvalue of the orientation tensor. If `shape = NULL`, the shape with
the larger likelihood is chosen.

## References

Mardia, K. V., & Jupp, P. E. (2000). Directional Statistics. John Wiley
& Sons Ltd.

## See also

[`watson_inference()`](https://tobiste.github.io/structr/reference/watson_inference.md)
for confidence regions, and
[`rwatson()`](https://tobiste.github.io/structr/reference/watson.md) to
simulate a distribution.

Other distribution-MLE:
[`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md),
[`dist.mle`](https://tobiste.github.io/structr/reference/dist.mle.md),
[`fisher_MLE()`](https://tobiste.github.io/structr/reference/fisher_MLE.md)

## Examples

``` r
r <- watson_MLE(example_lines)
print(r)
#> $muHat
#> Line object (n = 1):
#>  azimuth   plunge 
#> 69.09796 14.82125 
#> 
#> $kappaHat
#> [1] 9.811893
#> 
#> $shape
#> [1] "bipolar"
#> 
#> $d3
#> [1] 0.8904488
#> 
#> $eigenvalues
#> [1] 0.89044880 0.06736731 0.04218389
#> 

plot(example_lines)
points(r$muHat, col = "red", pch = 16, cex = 1.5)
```
