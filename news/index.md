# Changelog

## structr (development version)

- Stereonet plotting functions,
  e.g. [`stereo_greatcircle()`](https://tobiste.github.io/structr/reference/stereo_cones.md),
  omit rows with missing values. Colors, symbols, labels, and cone
  angles stay matched to the original rows. Previously, missing values
  gave an error in many functions. Written by Claude (Anthropic’s AI
  model).

## structr 0.2.2.9022 *01_01_2027*

Unless noted otherwise, the code changes below, their tests and
documentation, and this changelog were written by Claude (Anthropic’s AI
model) and double-checked by the package author, Tobias Stephan.

### Breaking changes

- Stress inversion:
  [`slip_inversion_hansen()`](https://tobiste.github.io/structr/reference/slip_inversion_hansen.md)
  and
  [`slip_inversion_yamaji_sato()`](https://tobiste.github.io/structr/reference/slip_inversion_yamaji_sato.md)
  return the stress tensor as `$sigma` instead of `$stress_tensor`. The
  misfit angles of Yamaji & Sato moved from `$alpha` and `$mean_alpha`
  to `$misfit`.
- [`slip_inversion_hansen()`](https://tobiste.github.io/structr/reference/slip_inversion_hansen.md)
  no longer needs `flip = TRUE` to correct an arbitrary sign of the
  solution.
- [`slip_inversion_wissi()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi.md)
  has a new objective function, so its results change. The arguments
  `gamma_max`, `n_anneal`, and `init_median` were removed, and
  `run_stage4` is now `uncertainty`.
- [`slip_inversion_wissi_polyphase()`](https://tobiste.github.io/structr/reference/slip_inversion_wissi_polyphase.md)
  now assigns faults to phases by k-means with stress tensors, and
  selects the number of phases with the BIC. `k` and `n_start` are new,
  `sigma_K_deg` was removed.
- [`fault_instability_criterion()`](https://tobiste.github.io/structr/reference/fault_instability_criterion.md)
  takes the stress tensor `sigma` instead of `R`.
- [`regression_gray()`](https://tobiste.github.io/structr/reference/regression-gray.md),
  [`regression_greatcircle_gray()`](https://tobiste.github.io/structr/reference/regression-gray.md),
  and
  [`regression_smallcircle_gray()`](https://tobiste.github.io/structr/reference/regression-gray.md):
  `sigma2` is now `sigma` (in degrees), `$r_squared` is a true R², and
  the residual sum of squares is in `$rss`. Lines and planes are fitted
  as axes; `axial = FALSE` gives the previous results.
- [`regression_greatcircle()`](https://tobiste.github.io/structr/reference/best_fit.md)
  and
  [`regression_smallcircle()`](https://tobiste.github.io/structr/reference/best_fit.md)
  fit the circle independently of the row order (`val = NULL`).
  Previously the row number was the default predictor.
  [`perm_rsq()`](https://tobiste.github.io/structr/reference/perm-rsq.md)
  now needs `val`.
- Lines and planes are treated as axes, and rays and vectors as directed
  data, in the statistics, distances, and densities. Many of these
  functions have an `axial` argument to override this.
- [`sph_dist()`](https://tobiste.github.io/structr/reference/sph-dist.md)
  includes the symmetry of pairs and faults. This also changes
  [`sph_cluster()`](https://tobiste.github.io/structr/reference/sph_cluster.md)
  and
  [`slip_inversion_simple()`](https://tobiste.github.io/structr/reference/slip_inversion_simple.md)
  for faults. `group = "trivial"` gives the previous distances.
- [`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md)
  uses `shift = TRUE` by default for pairs, and
  [`center()`](https://tobiste.github.io/structr/reference/center.md)
  uses `max_vertical = TRUE`. The meaning of `max_vertical` was inverted
  before, so the default output of
  [`center()`](https://tobiste.github.io/structr/reference/center.md)
  has the same orientation.
- The Woodcock strength of orientation data is calculated from the
  eigenvalues, which gives twice the previous value.
- [`confidence_ellipse()`](https://tobiste.github.io/structr/reference/confidence_ellipse.md)
  returns `$cov_inv` instead of `$cov`.
- [`rvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)
  and
  [`runif.spherical()`](https://tobiste.github.io/structr/reference/uniform-spherical.md)
  have a new default method (`"fisher"`), so the same seed gives
  different samples.
  [`runif.spherical()`](https://tobiste.github.io/structr/reference/uniform-spherical.md)
  lost the methods `"gss"` and `"sfs"`.
- [`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md)
  lost the argument `n_nonadapt`, and `mrl()` the argument `length`.
- `na.rm = TRUE` is now the default in all vector statistics.
- [`vollmer()`](https://tobiste.github.io/structr/reference/vollmer.md)
  divided the eigenvalues twice by the sample size, so the fabric
  intensity I was wrong. It is now the same as
  `shape_params()$Lisle_intensity`. The other indices are unchanged.
- [`defgrad_from_axisangle()`](https://tobiste.github.io/structr/reference/defgrad.md)
  gives a rotation for an axis of any length, and accepts a
  three-element vector as documented. Previously, only unit vectors gave
  correct results. This also affected
  [`defgrad_from_vectors()`](https://tobiste.github.io/structr/reference/defgrad.md),
  which now works for parallel and opposite vectors, too.
- [`hsu_plot()`](https://tobiste.github.io/structr/reference/hsu_plot.md)
  works for a single ellipsoid.

### New features

- Contouring: kernel density estimates with a von Mises-Fisher or a de
  la Vallée Poussin kernel (Schaeben, 1997) as alternatives to Kamb’s
  method, e.g.
  `contour(x, density.params = list(kernel = "poussin", halfwidth = 30))`.
  The new argument `levels` sets the contour levels.
- [`sph_cluster_modes()`](https://tobiste.github.io/structr/reference/sph_cluster_modes.md)
  and
  [`count_modes()`](https://tobiste.github.io/structr/reference/sph_cluster_modes.md):
  cluster algorithm of Schaeben (1984), which finds the number of
  clusters from the modes of the density. Also available as
  `sph_cluster(method = "modes")`.
- [`rotational_symmetry_test()`](https://tobiste.github.io/structr/reference/rotational_symmetry_test.md):
  tests for rotational symmetry of axes, pairs, and faults (Bachmann et
  al., 2010).
- Density, distribution, and quantile functions for spherical data:
  - uniform:
    [`dunif.spherical()`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
    [`punif.spherical()`](https://tobiste.github.io/structr/reference/uniform-spherical.md),
    [`qunif.spherical()`](https://tobiste.github.io/structr/reference/uniform-spherical.md)
  - von Mises-Fisher:
    [`pvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md),
    [`qvmf()`](https://tobiste.github.io/structr/reference/vonmises-fisher.md)
  - Watson:
    [`dwatson()`](https://tobiste.github.io/structr/reference/watson.md),
    [`pwatson()`](https://tobiste.github.io/structr/reference/watson.md),
    [`qwatson()`](https://tobiste.github.io/structr/reference/watson.md)
  - Bingham:
    [`dbingham()`](https://tobiste.github.io/structr/reference/rbing.md),
    [`pbingham()`](https://tobiste.github.io/structr/reference/rbing.md),
    [`qbingham()`](https://tobiste.github.io/structr/reference/rbing.md)
  - Kent:
    [`dkent()`](https://tobiste.github.io/structr/reference/kent.md),
    [`pkent()`](https://tobiste.github.io/structr/reference/kent.md),
    [`qkent()`](https://tobiste.github.io/structr/reference/kent.md)
  - Fisher-Bingham:
    [`dfb()`](https://tobiste.github.io/structr/reference/fisher-bingham.md)
- [`qqplot()`](https://tobiste.github.io/structr/reference/qqplot.md)
  draws Q-Q plots of the Fisher distribution for spherical data. For all
  other data it calls
  [`stats::qqplot()`](https://rdrr.io/r/stats/qqnorm.html).
- [`fisher_goodness_of_fit()`](https://tobiste.github.io/structr/reference/fisher_goodness_of_fit.md)
  also gives the two-variable test of Fisher et al. (1987).
- Conversion between vectors and polar, geographical, geological, and
  astronomical coordinates,
  e.g. [`polar_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md),
  [`geological_to_vec3()`](https://tobiste.github.io/structr/reference/spherical_to_vec3.md),
  [`vec3_to_line()`](https://tobiste.github.io/structr/reference/vec3_to_spherical.md),
  and
  [`vec3_to_galactic()`](https://tobiste.github.io/structr/reference/astronomical_coordinates.md).
- [`projected_mean()`](https://tobiste.github.io/structr/reference/projected_mean.md)
  has a method for pairs and faults.
- Most stereonet functions now accept `upper.hem`, `earea`, and
  `radius`.
- New datasets `fisher_B1` and `fisher_B2` from Fisher et al. (1987),
  added by Tobias Stephan.

### Bug fixes

Results of these functions may differ from earlier versions.

- Orientation classes:
  - [`Ray()`](https://tobiste.github.io/structr/reference/classes.md)
    turned horizontal vectors by 180°, and
    [`Pair()`](https://tobiste.github.io/structr/reference/classes.md)
    and
    [`Fault()`](https://tobiste.github.io/structr/reference/classes.md)
    failed for rays.
  - [`Fault_rake()`](https://tobiste.github.io/structr/reference/Fault_components.md)
    folded rakes above 90°, and
    [`Fault_from_rake()`](https://tobiste.github.io/structr/reference/fault-rake.md)
    was wrong for rakes between 180° and 360°. They are now exact
    inverses.
  - `Fault_sense(steps = 8)` centers its classes on the pure types,
    e.g. normal is 67.5° to 112.5°.
  - [`correct_pair()`](https://tobiste.github.io/structr/reference/pair_correct.md)
    lost the sense of faults, and
    [`rotate()`](https://tobiste.github.io/structr/reference/rotate.md)
    inverted it.
- Statistics:
  - The geodesic mean and variance were wrong for steep faults that dip
    in opposite directions.
  - Mean, Fisher statistics, and standard deviation of lines and planes
    no longer depend on which end of the axis is used.
  - [`bingham_inference()`](https://tobiste.github.io/structr/reference/bingham_inference.md)
    ignored the sample size.
  - The goodness-of-fit test of
    [`regression_gray()`](https://tobiste.github.io/structr/reference/regression-gray.md)
    always gave p = 1.
  - [`bingham_MLE()`](https://tobiste.github.io/structr/reference/bingham_MLE.md)
    and
    [`watson_MLE()`](https://tobiste.github.io/structr/reference/watson_MLE.md)
    solve the exact equations instead of using lookup tables.
- Orientation tensor and ellipsoids:
  - [`ortensor()`](https://tobiste.github.io/structr/reference/ortensor.md)
    squared the weights, and
    [`inertia_tensor()`](https://tobiste.github.io/structr/reference/inertia.md)
    ignored them.
  - [`shape_params()`](https://tobiste.github.io/structr/reference/strain_shape.md)
    failed for ellipsoids, and
    [`principal_stretch()`](https://tobiste.github.io/structr/reference/strain_shape.md)
    was wrong for deformation gradients.
  - [`center()`](https://tobiste.github.io/structr/reference/center.md)
    mirrored some datasets and lost the class of rays and pairs.
- Stress inversion:
  - Confidence intervals of the bootstrap are now percentiles. Before,
    they were intervals of the bootstrap mean and far too narrow, as
    were the confidence regions of the stress axes.
  - The confidence interval of SHmax used the wrong stress ratio.
  - [`slip_inversion_angelier()`](https://tobiste.github.io/structr/reference/slip_inversion_angelier.md)
    did not search the full range of solutions.
  - [`stress_shape()`](https://tobiste.github.io/structr/reference/stress_shape.md)
    never returned a thrust regime, and
    [`principal_fault()`](https://tobiste.github.io/structr/reference/principal_fault.md)
    gave the wrong sense for thrusts.
- Stereonets and density:
  - Kamb densities handle weights correctly, and the linear and square
    smoothing work.
  - [`assign_col()`](https://tobiste.github.io/structr/reference/assign-color.md)
    colored by position instead of value.
  - [`slerp()`](https://tobiste.github.io/structr/reference/slerp.md)
    used the cosine of the angle instead of the angle.
  - Great circles, small circles, and paths are cut exactly at the edge
    of the stereonet.

### Documentation and tests

- Vignettes on orientation plots, statistics, regression, and
  paleostress corrected and extended, including comparisons of the
  density and the stress inversion methods.
- New tests for density estimation, clustering, rotational symmetry, Q-Q
  plots, distributions, vector statistics, orientation tensors,
  inference and regression, and stress inversion.

## structr 0.2.2.9019 *18_11_2026*

- Initial CRAN submission.
- Error fix in
  [`RGN_plot()`](https://tobiste.github.io/structr/reference/RGN_plot.md)
- New CI estimation for RGN method: The original interval was the
  standard error of the bootstrap mean, so it narrowed as you added
  resamples, which is not a measure of uncertainty in Wm. The new
  percentile interval spans the actual spread of the bootstrap
  estimates, and it handles θ error through per-clast classification
  probabilities instead of a hard 3° margin. Measurement error still
  isn’t in the interval itself, so the p_min sweep is what shows how
  sensitive the result is to that error.

## structr 0.1

- Initial
