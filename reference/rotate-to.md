# Rotate Vector From One Orientation To Another

Helper function to rotate a vector from one orientation to an target
orientation by finding the rotation axis and angle.

## Usage

``` r
rotate_ab(x, a = x, b)

rotate_to(x, b)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- a:

  Origin vector orientation, object of class `"Vec3"`, `"Line"`,
  `"Ray"`, or `"Plane"`

- b:

  Target vector orientation, object of class `"Vec3"`, `"Line"`,
  `"Ray"`, or `"Plane"`.

## Value

objects of same class as `x`

## See also

[`rotate()`](https://tobiste.github.io/structr/reference/rotate.md)

## Examples

``` r
veca <- Vec3(1, 0, 0)
vecb <- Vec3(0, 0, 1)
rotate_ab(example_planes[1, ], veca, vecb)
#> Error in rotate_ab(example_planes[1, ], veca, vecb): could not find function "rotate_ab"
```
