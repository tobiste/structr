# Angular Distance Matrix for Orientation Vectors

This function computes and returns the matrix of the angles between the
rows of a data matrix.

## Usage

``` r
sph_dist(x, ...)

# Default S3 method
sph_dist(x, axial = .is_axis(x), ...)

# S3 method for class 'Pair'
sph_dist(x, group = NULL, ...)
```

## Arguments

- x:

  object of class `"Vec3"`, `"Line"`, `"Ray"`, `"Plane"`, `"Pair"`, or
  `"Fault"`, where the rows are the observations and the columns are the
  coordinates.

- ...:

  optional parameters passed to
  [`stats::as.dist()`](https://rdrr.io/r/stats/dist.html), i.e. `diag`
  and `upper`

- axial:

  logical. Whether \\\mathbf{x}\\ and \\-\mathbf{x}\\ are the same, i.e.
  distances are never more than 90°. By default, `TRUE` for lines and
  planes, and `FALSE` for rays and vectors, as in
  [`angle()`](https://tobiste.github.io/structr/reference/vector-angle.md).

- group:

  Symmetry group of the pairs or faults, see
  [`symmetry_group()`](https://tobiste.github.io/structr/reference/symmetry_group.md).
  The distance is the smallest one between equivalent orientations. By
  default, `"line_in_plane"` for pairs (four equivalent rotations) and
  `"ray_in_plane"` for faults (two equivalent rotations), as in
  [`geodesic_mean_pair()`](https://tobiste.github.io/structr/reference/mean-pair.md).
  Use `"trivial"` to ignore the symmetry.

## Value

object of class [`stats::dist()`](https://rdrr.io/r/stats/dist.html).
The distances are in radians for all classes of `x`.

## Examples

``` r
set.seed(20250411)
sph_dist(rvmf(10, mu = Line(90, 0), k = 20))
#>            1         2         3         4         5         6         7
#> 2  0.5316920                                                            
#> 3  0.4422294 0.5729971                                                  
#> 4  0.6806529 0.1503576 0.6934567                                        
#> 5  0.7751874 0.3830800 0.5414584 0.3643964                              
#> 6  0.3435131 0.1895229 0.4862075 0.3372463 0.5088701                    
#> 7  0.6057872 0.1317913 0.5404431 0.1614096 0.2514630 0.2856236          
#> 8  0.8107022 0.3505965 0.9232684 0.2480030 0.5947807 0.4900391 0.4083724
#> 9  0.3237612 0.4755942 0.1350183 0.6103663 0.5366085 0.3622365 0.4710685
#> 10 0.1771803 0.3995268 0.5256069 0.5401934 0.7116648 0.2149352 0.5001337
#>            8         9
#> 2                     
#> 3                     
#> 4                     
#> 5                     
#> 6                     
#> 7                     
#> 8                     
#> 9  0.8242450          
#> 10 0.6412848 0.3912586

# faults, with and without their symmetry
sph_dist(simongomez[1:5, ])
#>           1         2         3         4
#> 2 1.0289939                              
#> 3 0.3713088 0.9602644                    
#> 4 0.6454506 0.7992219 0.3131587          
#> 5 0.5677853 0.9875062 0.2282097 0.2328833
sph_dist(simongomez[1:5, ], group = "trivial")
#>           1         2         3         4
#> 2 1.0289939                              
#> 3 0.3713088 0.9602644                    
#> 4 3.0105654 2.3973030 2.9860772          
#> 5 3.0796124 2.1768560 3.0894949 0.2328833
```
