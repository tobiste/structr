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
#>               x           y           z
#> [1,] 0.89851988  0.41845545 -0.13250309
#> [2,] 0.91393050 -0.34970220 -0.20600826
#> [3,] 0.02934633 -0.52800968 -0.84873115
#> [4,] 0.99605944 -0.02501666  0.08508681
#> [5,] 0.93097907  0.08996172  0.35381472
#> [6,] 0.83054945 -0.38640635 -0.40109567
tail(x)
#> Vector (Vec3) object (n = 6):
#>              x            y          z
#> [1,] 0.9309791  0.089961724  0.3538147
#> [2,] 0.8305495 -0.386406347 -0.4010957
#> [3,] 0.9899456 -0.002001337  0.1414345
#> [4,] 0.6187309  0.222523188  0.7534292
#> [5,] 0.8795961  0.335761300 -0.3370089
#> [6,] 0.9638253  0.151078715  0.2195813
```
