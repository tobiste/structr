# Point density at counting stations

Point density at counting stations

## Usage

``` r
count_points(grid, xyz, FUN, sigma, weights, axial = TRUE)
```

## Arguments

- grid:

  m x 3 matrix, unit vectors of the counting stations

- xyz:

  n x 3 matrix, unit vectors of the data (axes)

- FUN, sigma:

  see
  [`density_calc()`](https://tobiste.github.io/structr/reference/density.md)

- weights:

  numeric vector of length n

- axial:

  see
  [`density_calc()`](https://tobiste.github.io/structr/reference/density.md)

## Value

numeric vector of length m

## Details

The weights are scaled so that they sum up to the effective sample size
\\n_e = (\sum w)^2 / \sum w^2\\, which is n for equal weights. The
expected value and the standard deviation in `FUN` are then also valid
for weighted data.
