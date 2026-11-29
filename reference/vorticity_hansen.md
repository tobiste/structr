# Convert Hansen's vorticity parameter to the kinematic vorticity number.

Convert Hansen's vorticity parameter to the kinematic vorticity number.

## Usage

``` r
vorticity_hansen(omega, phi = log(Y/Z)/log(X/Z), X = NULL, Y = NULL, Z = NULL)
```

## Arguments

- omega:

  numeric. Hansen's vorticity magnitude

- phi:

  numeric. Finite strain geometry parameter (see details)

- X, Y, Z:

  numeric. Finite stretching axes.

## Value

numeric. The kinematic vorticity number

## Details

The kinematic vorticity number \\W_k\\ can be derived from Hansen's
vorticity magnitude parameter \\\omega\\ via \$\$ W_k =
\frac{\|\omega\|}{ \sqrt{2} \sqrt{1 + \varphi^2 - (1 + \varphi)^2 / 3}}
\$\$ where \\\varphi = \frac{\ln(Y/Z)}{\ln(X/Z)}\\ is the finite strain
geometry with the finite stretching axes \\X \ge Y \ge Z\\.

Without quantitative markers you can only classify \\\varphi\\
qualitatively. L-tectonites point to \\\varphi \to 0\\, S-tectonites to
\\\varphi \to 1\\, and L–S tectonites to \\\varphi \approx 0.5\\. In the
latter case, the equation reduces to \\W_k = \|\omega\|\\.

## See also

[`slip_inversion_hansen()`](https://tobiste.github.io/structr/reference/slip_inversion_hansen.md)

## Examples

``` r
vorticity_hansen(0.87, phi = c(1, 0.5, 0))
#> [1] 0.6151829 0.8700000       Inf
```
