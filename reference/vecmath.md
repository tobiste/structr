# Vector Algebra

Vector Algebra

## Usage

``` r
vector_length(x)

vector_norm(x)

# S3 method for class 'spherical'
crossprod(x, y = NULL, ...)

dotprod(x, y)

project(x, y)

# S3 method for class 'spherical'
project(x, y)

reject(x, y)

# S3 method for class 'spherical'
reject(x, y)

transform_linear(x, A, norm = FALSE)
```

## Arguments

- x, y:

  objects of class `"Vec3"`, `"Line"`, `"Ray"`, or `"Plane"`, where the
  rows are the observations and the columns are the coordinates. If one
  of them has a single row, it is combined with every row of the other.

- ...:

  arguments passed to function call

- A:

  numeric 3x3 matrix. Transformation matrix.

- norm:

  logical. If `TRUE`, the transformed vectors are normalized to unit
  length. Only relevant for `"Vec3"` objects.

## Value

[`crossprod()`](https://rdrr.io/r/base/crossprod.html), `project()`,
`reject()`, and `transform_linear()` return an object of same class as
`x`, i.e. one of `"Vec3"`, `"Line"`, `"Ray"` or `"Plane"`.
`vector_norm()` returns a `"Vec3"` object. `vector_length()` and
`dotprod()` return a real number.

## Details

- `vector_length()`:

  the length of a vector: \\\|\|x\|\| = \sqrt{x_1^2 + x_2^2 + x_3^2}\\

- `vector_norm()`:

  the normalized vector: \\\hat{x} = \frac{x}{\|\|x\|\|}\\

- [`crossprod()`](https://rdrr.io/r/base/crossprod.html):

  the cross-product of two vectors, i.e. the vector perpendicular to the
  2 vectors: \$\$x \times y = (x_2 y_3 - x_3 y_2, x_3 y_1 - x_1 y_3, x_1
  y_2 - x_2 y_1)\$\$ If `y = NULL`, it is taken to be the same vector as
  `x`, which gives the zero vector.

- `dotprod()`:

  the dot product of two vectors: \\x \cdot y = x_1 y_1 + x_2 y_2 + x_3
  y_3\\

- `project()`:

  projection of `x` onto `y`: \$\$proj_y(x) = \frac{x \cdot
  y}{\|\|y\|\|^2} y\$\$

- `reject()`:

  rejection of `x` from `y`, i.e. the part of `x` that is perpendicular
  to `y`: \$\$x - proj_y(x)\$\$

- `transform_linear()`:

  Linear transformation of a vector by a 3x3 matrix: \\x' = A x\\. The
  pole \\n\\ of a `"Plane"` does not deform like a line. It is
  transformed by \\n' = (A^{-1})^T n\\, so that lines within the plane
  stay within the plane. For rotations, both are the same.

## See also

[`angle()`](https://tobiste.github.io/structr/reference/vector-angle.md)
for the angle between vectors,
[`rotate()`](https://tobiste.github.io/structr/reference/rotate.md)

## Examples

``` r
vec1 <- Vec3(1, 0, 0)
vec2 <- Vec3(1, 0, 1)

vector_length(vec2) # length of a vector
#> [1] 1.414214
vector_norm(vec2) # normalized vector
#> Vector (Vec3) object (n = 1):
#>         x         y         z 
#> 0.7071068 0.0000000 0.7071068 
crossprod(vec1, vec2) # cross product
#> Vector (Vec3) object (n = 1):
#>  x  y  z 
#>  0 -1  0 
dotprod(vec1, vec2) # dot product
#> [1] 1
project(vec1, vec2) # projection of a vector
#> Vector (Vec3) object (n = 1):
#>   x   y   z 
#> 0.5 0.0 0.5 
reject(vec1, vec2) # rejection of a vector
#> Vector (Vec3) object (n = 1):
#>    x    y    z 
#>  0.5  0.0 -0.5 
transform_linear(vec1, matrix(runif(9), 3, 3)) # linear transformation
#> Vector (Vec3) object (n = 1):
#>         x         y         z 
#> 0.6096432 0.2388168 0.4666022 
```
