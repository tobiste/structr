# Permutation Tests of Regressions

`perm_rsq` retrieves the \\R^2\\ values from successful `n_perm`
permutations of a regression function. `perm_rsq_pvalue` post-processes
this vector to count how many of its entries exceed the original \\R^2\\
value. That fraction is a p-value for the null hypothesis that the
regression result is meaningless, i.e. that `x` does not depend on `val`
(Davis and Titus, 2017, Section 6.2).

## Usage

``` r
perm_rsq(n_perm, FUN, x, val, ...)

perm_rsq_pvalue(r_perm, r)
```

## Arguments

- n_perm:

  A real number (positive integer). The number of permutations to try.

- FUN:

  An R function with the arguments `x` and `val`. Must return a result
  list with fields `convergence`, `min_eigenvalue`, `r_squared`.
  Typically
  [`regression_greatcircle()`](https://tobiste.github.io/structr/reference/best_fit.md)
  or
  [`regression_smallcircle()`](https://tobiste.github.io/structr/reference/best_fit.md).

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, the vectors
  of the regression.

- val:

  A real vector. The values of the independent variable, which are
  permuted. Same length as `x`.

- ...:

  Other arguments passed to `FUN`.

- r_perm:

  vector of permutated \\R^2\\ values

- r:

  original \\R^2\\ value, or the result of `FUN` for the original data
  (with the same `val`)

## Value

`perm_rsq` returns a a real vector. The maximum length is `n_perm`.
Often the length is less than `n_perm`, because the regression failed
(as signaled by `convergence != 0` or `min_eigenvalue <= 0`).

`perm_rsq_pvalue` returns the p-value.

## References

Davis, J.R. and Titus, S.J. (2017). Modern methods of analysis for
three-dimensional orientational data. Journal of Structural Geology, 96,
65–89.
[doi:10.1016/j.jsg.2017.01.002](https://doi.org/10.1016/j.jsg.2017.01.002)

## See also

Other geodesic-regression:
[`best_fit`](https://tobiste.github.io/structr/reference/best_fit.md)

## Examples

``` r
set.seed(20250411)
# Lines along a profile
km <- sort(runif(20, 0, 50))
l <- Line(20 + 0.5 * km, rnorm(20, 10, 10))

# original regression
r <- regression_greatcircle(l, val = km)

# permutation test
pr <- perm_rsq(100, FUN = regression_greatcircle, x = l, val = km)

# p-value
perm_rsq_pvalue(pr, r)
#> [1] 0.01
```
