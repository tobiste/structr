# Maximum likelihood estimation of the Bingham distribution parameters.

MLE parameters of a Bingham distribution for anisotropic axial vectors.
The Bingham probability density is proportional to \\\exp{(-x^T A x)}\\,
not \\\exp{(x^T A x)}\\.

## Usage

``` r
bingham_MLE(x, w = NULL, n_steps = 1000L)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates. All are
  treated as axes.

- w:

  optional weights for each observation in `x`. A vector of real numbers
  (non-negative), of length equal to `x`. They need not sum to 1; the
  function automatically normalizes them to do so.

- n_steps:

  A real number (positive integer). The maximum number of steps to use
  in the numerical optimization.

## Value

A list with members

- `error`:

  integer; increase `n_steps` if `error` != 0,

- `minEigenvalue`:

  the minimum eigenvalue of the Hessian at the putative optimum; worry
  if this is not positive,

- `A`:

  symmetric 3x3 real matrix A,

- `values`:

  the eigenvalues of A in ascending order; sum to zero, and

- `vectors`:

  the eigenvectors of A, one in each row. The first one is the mode of
  the distribution. Object of class `"Vec3"` if `x` is a `"Vec3"`
  object, and `"Line"` otherwise.

## Details

`A` has the same eigenvectors as the orientation tensor. Its eigenvalues
maximize the likelihood, using the exact normalizing constant. The
density does not change if a constant is added to all eigenvalues. Here,
they sum to zero.

## See also

[`bingham_inference()`](https://tobiste.github.io/structr/reference/bingham_inference.md)
for confidence regions, and
[`rbingham()`](https://tobiste.github.io/structr/reference/rbing.md) to
simulate a distribution.

Other distribution-MLE:
[`dist.mle`](https://tobiste.github.io/structr/reference/dist.mle.md),
[`fisher_MLE()`](https://tobiste.github.io/structr/reference/fisher_MLE.md),
[`watson_MLE()`](https://tobiste.github.io/structr/reference/watson_MLE.md)

## Examples

``` r
set.seed(2025041)
r <- bingham_MLE(example_planes)
print(r)
#> $error
#> [1] 0
#> 
#> $minEigenvalue
#> [1] 0.05819045
#> 
#> $A
#>           [,1]     [,2]       [,3]
#> [1,] -2.125098 1.572714  1.0024784
#> [2,]  1.572714 2.850723  1.3467555
#> [3,]  1.002478 1.346756 -0.7256253
#> 
#> $values
#> [1] -2.789272 -1.063353  3.852625
#> 
#> $vectors
#> Line object (n = 3):
#>        azimuth   plunge
#> [1,] 169.08091 19.46169
#> [2,] 300.98901 62.11934
#> [3,]  72.03016 19.15562
#> 

stereoplot()
points(example_planes, cex = 0.7)
points(r$vectors, col = "red", pch = 16, cex = 1.5)

rnd <- rbingham(100, r$A, "Plane")
points(rnd, col = "grey", cex = 0.7, pch = 16)
```
