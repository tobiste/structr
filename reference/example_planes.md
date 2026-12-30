# Planes orientations as "Plane" objects

200 foliation measurements from a folded metasedimentary sequence in the
Quetico Subprovince (Stephan et al., 2025)

## Usage

``` r
data('example_planes')
```

## Format

An object of class `Plane`

## References

Stephan, T., Phillips, N., Tiitto, H., Perez, A., Nwakanma, M., Creaser,
R., & Hollings, P. (2025). Going with the flow - Changes of vorticity
control gold enrichment in Archean shear zones (Shebandowan Greenstone
Belt, Superior Province, Canada). Journal of Structural Geology, 201,
105542.
[doi:10.1016/j.jsg.2025.105542](https://doi.org/10.1016/j.jsg.2025.105542)

## See also

Other datasets:
[`angelier1990`](https://tobiste.github.io/structr/reference/angelier1990.md),
[`example_lines`](https://tobiste.github.io/structr/reference/example_lines.md),
[`example_lines_df`](https://tobiste.github.io/structr/reference/example_lines_df.md),
[`example_planes_df`](https://tobiste.github.io/structr/reference/example_planes_df.md),
[`fisher_B1`](https://tobiste.github.io/structr/reference/fisher_B1.md),
[`fisher_B2`](https://tobiste.github.io/structr/reference/fisher_B2.md),
[`gray_example`](https://tobiste.github.io/structr/reference/gray_example.md),
[`holst`](https://tobiste.github.io/structr/reference/holst.md),
[`hossack1968`](https://tobiste.github.io/structr/reference/hossack1968.md),
[`osmundsen2010`](https://tobiste.github.io/structr/reference/osmundsen2010.md),
[`ramsay`](https://tobiste.github.io/structr/reference/ramsay.md),
[`shebandowan`](https://tobiste.github.io/structr/reference/shebandowan.md),
[`simongomez`](https://tobiste.github.io/structr/reference/simongomez.md),
[`strabo_prj`](https://tobiste.github.io/structr/reference/strabo_prj.md)

## Examples

``` r
data("example_planes")
head(example_planes)
#> Plane object (n = 6):
#>      dip_direction dip
#> [1,]           142  52
#> [2,]           135  43
#> [3,]           148  42
#> [4,]           150  46
#> [5,]           139  51
#> [6,]           158  51
```
