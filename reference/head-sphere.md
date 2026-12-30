# Return the First or Last Parts of a Spherical Object

Returns the first or last parts of a vector.

## Usage

``` r
# S3 method for class 'spherical'
head(x, n = 6L, ...)

# S3 method for class 'spherical'
tail(x, n = 6L, ...)
```

## Arguments

- x:

  objects of class `"Vec3"`, `"Line"`, `"Plane"`, `"Pair"`, or `"Fault`

- n:

  an integer vector of length up to `dim(x)` (or 1, for non-dimensioned
  objects). A `logical` is silently coerced to integer. Values specify
  the indices to be selected in the corresponding dimension (or along
  the length) of the object. A positive value of `n[i]` includes the
  first/last `n[i]` indices in that dimension, while a negative value
  excludes the last/first `abs(n[i])`, including all remaining indices.
  `NA` or non-specified values (when `length(n) < length(dim(x))`)
  select all indices in that dimension. Must contain at least one
  non-missing value.

- ...:

  arguments to be passed to or from other methods.

## Examples

``` r
x <- rvmf(n = 10)
head(x)
#> Vector (Vec3) object (n = 6):
#>               x           y          z
#> [1,]  0.5782507  0.77779717 -0.2462879
#> [2,]  0.6398883 -0.66211954 -0.3900521
#> [3,] -0.9516243 -0.16230833 -0.2608970
#> [4,]  0.9829857 -0.05181198  0.1762232
#> [5,]  0.7091568  0.17373967  0.6833090
#> [6,]  0.3185841 -0.65764585 -0.6826464
tail(x)
#> Vector (Vec3) object (n = 6):
#>               x            y          z
#> [1,]  0.7091568  0.173739671  0.6833090
#> [2,]  0.3185841 -0.657645852 -0.6826464
#> [3,]  0.9566793 -0.004119357  0.2911148
#> [4,] -0.3325242  0.267132943  0.9044709
#> [5,]  0.5038959  0.609639943 -0.6119052
#> [6,]  0.8455974  0.302583544  0.4397820
```
