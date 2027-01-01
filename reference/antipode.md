# Antipode Vector

Returns the opposite vector

## Usage

``` r
antipode(x, ...)

# Default S3 method
antipode(x, ...)

# S3 method for class 'Line'
antipode(x, ...)

# S3 method for class 'Plane'
antipode(x, ...)

# S3 method for class 'Pair'
antipode(x, ...)

# S3 method for class 'Ray'
antipode(x, ...)

# S3 method for class 'Fault'
antipode(x, ...)
```

## Arguments

- x:

  a spherical object

- ...:

  arguments passed to function call

## Value

object of same class as `x`. Lines, planes, and pairs have no direction
and are returned unchanged. The antipode of a `"Fault"` has the opposite
slip, i.e. the opposite sense.

## Examples

``` r
Line(120, 55) |> antipode()
#> Line object (n = 1):
#> azimuth  plunge 
#>     120      55 
Ray(120, 55) |> antipode()
#> Ray object (n = 1):
#> azimuth  plunge 
#>     300     -55 
Fault(120, 50, 120, 50, sense = 1) |> antipode()
#> Fault object (n = 1):
#> dip_direction           dip       azimuth        plunge         sense 
#>           120            50           120            50            -1 
```
