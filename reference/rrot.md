# Random Rotation Matrices

Uniformly distributed random sample of rotation matrices in SO(3).

## Usage

``` r
rrot(n = 100)
```

## Arguments

- n:

  integer. Number of random samples to be generated.

## Value

list of rotation matrices

## Details

The matrices follow from unit quaternions that are uniformly distributed
on the four-dimensional unit sphere. Any vector that is rotated by such
a matrix is uniformly distributed on the sphere.

## See also

Other spherical distributions:
[`fisher-bingham`](https://tobiste.github.io/structr/reference/fisher-bingham.md),
[`kent`](https://tobiste.github.io/structr/reference/kent.md),
[`rbing`](https://tobiste.github.io/structr/reference/rbing.md),
[`uniform-spherical`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
[`vonmises-fisher`](https://tobiste.github.io/structr/reference/vonmises-fisher.md),
[`watson`](https://tobiste.github.io/structr/reference/watson.md)

## Examples

``` r
set.seed(20250411)
# Generate 10 random SO(3) rotation matrices
r <- rrot(10)

# convert SO(3) matrices to "Pair"
rp <- lapply(r, rot2pair) |> lapply(unclass)
rp <- do.call(rbind, args = rp) |>
  as.Pair()

# plot pairs
plot(rp)
```
