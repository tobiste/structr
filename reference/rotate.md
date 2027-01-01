# Vector Rotation

Vector Rotation

## Usage

``` r
rotate(x, rotaxis, rotangle)

# S3 method for class 'spherical'
rotate(x, rotaxis, rotangle)

# S3 method for class 'Pair'
rotate(x, rotaxis, rotangle)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- rotaxis:

  Axis of rotation given as object of class `"Vec3"`, `"Line"`, `"Ray"`,
  or `"Plane"` (rotation about the pole). Can have any length. Either
  one axis or one for each row of `x`.

- rotangle:

  numeric. Angle of rotation in radians if `rotaxis` is a `"Vec3"`
  object, and in degrees if `rotaxis` is a `"Line"`, `"Ray"` or
  `"Plane"` object (regardless of the class of `x`). Either one angle or
  one for each row of `x`. If `x` has a single row, it is rotated by
  every angle. Right-hand-rule convention: rotation is counterclockwise
  for positive angles.

## Value

objects of same class as `x`

## See also

[`defgrad_from_axisangle()`](https://tobiste.github.io/structr/reference/defgrad.md);
[`transform_linear()`](https://tobiste.github.io/structr/reference/vecmath.md)

## Examples

``` r
vec1 <- Vec3(1, 0, 0)
vec2 <- Vec3(0, 0, 1)
rotate(vec1, vec2, pi / 2)
#> Vector (Vec3) object (n = 1):
#>            x            y            z 
#> 2.220446e-16 1.000000e+00 0.000000e+00 

# rotate a line by several angles
rotate(Line(120, 50), Line(10, 30), c(0, 45, 90))
#> Line object (n = 3):
#>       azimuth   plunge
#> [1,] 120.0000 50.00000
#> [2,] 210.5039 70.01332
#> [3,] 270.0842 38.27335

# rotate Fault data (sense of motion changes!)
rotate(simongomez[1:5, ], Ray(90, 10), 80)
#> Fault object (n = 5):
#>      dip_direction      dip  azimuth   plunge sense
#> [1,]     250.46711 42.09286 250.9936 42.09166     1
#> [2,]      92.59349 82.28746 142.7678 78.06032    -1
#> [3,]     281.39043 44.48230 249.1242 39.70735     1
#> [4,]     293.63164 59.35347 246.4979 48.94592     1
#> [5,]     296.64621 46.49228 259.0021 39.83414     1
```
