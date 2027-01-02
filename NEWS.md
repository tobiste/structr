# structr (development version)

---
editor_options: 
  markdown: 
    wrap: 72
---

-   Stereonet plotting functions, e.g. `stereo_greatcircle()`, omit rows
    with missing values. Colors, symbols, labels, and cone angles stay
    matched to the original rows. Previously, missing values gave an
    error in many functions. Written by Claude (Anthropic's AI model).

# structr 0.2.2.9022 _01_01_2027_

Unless noted otherwise, the code changes below, their tests and
documentation, and this changelog were written by Claude (Anthropic's AI
model) and double-checked by the package author, Tobias Stephan.

## Breaking changes

-   Stress inversion: `slip_inversion_hansen()` and
    `slip_inversion_yamaji_sato()` return the stress tensor as `$sigma`
    instead of `$stress_tensor`. The misfit angles of Yamaji & Sato
    moved from `$alpha` and `$mean_alpha` to `$misfit`.
-   `slip_inversion_hansen()` no longer needs `flip = TRUE` to correct
    an arbitrary sign of the solution.
-   `slip_inversion_wissi()` has a new objective function, so its results
    change. The arguments `gamma_max`, `n_anneal`, and `init_median` were
    removed, and `run_stage4` is now `uncertainty`.
-   `slip_inversion_wissi_polyphase()` now assigns faults to phases by
    k-means with stress tensors, and selects the number of phases with
    the BIC. `k` and `n_start` are new, `sigma_K_deg` was removed.
-   `fault_instability_criterion()` takes the stress tensor `sigma`
    instead of `R`.
-   `regression_gray()`, `regression_greatcircle_gray()`, and
    `regression_smallcircle_gray()`: `sigma2` is now `sigma` (in
    degrees), `$r_squared` is a true R², and the residual sum of squares
    is in `$rss`. Lines and planes are fitted as axes; `axial = FALSE`
    gives the previous results.
-   `regression_greatcircle()` and `regression_smallcircle()` fit the
    circle independently of the row order (`val = NULL`). Previously the
    row number was the default predictor. `perm_rsq()` now needs `val`.
-   Lines and planes are treated as axes, and rays and vectors as
    directed data, in the statistics, distances, and densities. Many of
    these functions have an `axial` argument to override this.
-   `sph_dist()` includes the symmetry of pairs and faults. This also
    changes `sph_cluster()` and `slip_inversion_simple()` for faults.
    `group = "trivial"` gives the previous distances.
-   `ortensor()` uses `shift = TRUE` by default for pairs, and `center()`
    uses `max_vertical = TRUE`. The meaning of `max_vertical` was
    inverted before, so the default output of `center()` has the same
    orientation.
-   The Woodcock strength of orientation data is calculated from the
    eigenvalues, which gives twice the previous value.
-   `confidence_ellipse()` returns `$cov_inv` instead of `$cov`.
-   `rvmf()` and `runif.spherical()` have a new default method
    (`"fisher"`), so the same seed gives different samples.
    `runif.spherical()` lost the methods `"gss"` and `"sfs"`.
-   `bingham_MLE()` lost the argument `n_nonadapt`, and `mrl()` the
    argument `length`.
-   `na.rm = TRUE` is now the default in all vector statistics.
-   `vollmer()` divided the eigenvalues twice by the sample size, so the fabric 
intensity I was wrong. It is now the same as `shape_params()$Lisle_intensity`. The other indices are unchanged.
-   `defgrad_from_axisangle()` gives a rotation for an axis of any length, and 
accepts a three-element vector as documented. Previously, only unit vectors gave 
correct results. This also affected `defgrad_from_vectors()`, which now works for parallel and opposite vectors, too.
-   `hsu_plot()` works for a single ellipsoid.

## New features

-   Contouring: kernel density estimates with a von Mises-Fisher or a de
    la Vallée Poussin kernel (Schaeben, 1997) as alternatives to Kamb's
    method, e.g.
    `contour(x, density.params = list(kernel = "poussin", halfwidth = 30))`.
    The new argument `levels` sets the contour levels.
-   `sph_cluster_modes()` and `count_modes()`: cluster algorithm of
    Schaeben (1984), which finds the number of clusters from the modes of
    the density. Also available as `sph_cluster(method = "modes")`.
-   `rotational_symmetry_test()`: tests for rotational symmetry of axes,
    pairs, and faults (Bachmann et al., 2010).
-   Density, distribution, and quantile functions for spherical data:
    -   uniform: `dunif.spherical()`, `punif.spherical()`,
        `qunif.spherical()`
    -   von Mises-Fisher: `pvmf()`, `qvmf()`
    -   Watson: `dwatson()`, `pwatson()`, `qwatson()`
    -   Bingham: `dbingham()`, `pbingham()`, `qbingham()`
    -   Kent: `dkent()`, `pkent()`, `qkent()`
    -   Fisher-Bingham: `dfb()`
-   `qqplot()` draws Q-Q plots of the Fisher distribution for spherical
    data. For all other data it calls `stats::qqplot()`.
-   `fisher_goodness_of_fit()` also gives the two-variable test of
    Fisher et al. (1987).
-   Conversion between vectors and polar, geographical, geological, and
    astronomical coordinates, e.g. `polar_to_vec3()`,
    `geological_to_vec3()`, `vec3_to_line()`, and `vec3_to_galactic()`.
-   `projected_mean()` has a method for pairs and faults.
-   Most stereonet functions now accept `upper.hem`, `earea`, and
    `radius`.
-   New datasets `fisher_B1` and `fisher_B2` from Fisher et al. (1987),
    added by Tobias Stephan.

## Bug fixes

Results of these functions may differ from earlier versions.

-   Orientation classes:
    -   `Ray()` turned horizontal vectors by 180°, and `Pair()` and
        `Fault()` failed for rays.
    -   `Fault_rake()` folded rakes above 90°, and `Fault_from_rake()`
        was wrong for rakes between 180° and 360°. They are now exact
        inverses.
    -   `Fault_sense(steps = 8)` centers its classes on the pure types,
        e.g. normal is 67.5° to 112.5°.
    -   `correct_pair()` lost the sense of faults, and `rotate()` inverted
        it.
-   Statistics:
    -   The geodesic mean and variance were wrong for steep faults that
        dip in opposite directions.
    -   Mean, Fisher statistics, and standard deviation of lines and
        planes no longer depend on which end of the axis is used.
    -   `bingham_inference()` ignored the sample size.
    -   The goodness-of-fit test of `regression_gray()` always gave
        p = 1.
    -   `bingham_MLE()` and `watson_MLE()` solve the exact equations
        instead of using lookup tables.
-   Orientation tensor and ellipsoids:
    -   `ortensor()` squared the weights, and `inertia_tensor()` ignored
        them.
    -   `shape_params()` failed for ellipsoids, and `principal_stretch()`
        was wrong for deformation gradients.
    -   `center()` mirrored some datasets and lost the class of rays and
        pairs.
-   Stress inversion:
    -   Confidence intervals of the bootstrap are now percentiles. Before,
        they were intervals of the bootstrap mean and far too narrow, as
        were the confidence regions of the stress axes.
    -   The confidence interval of SHmax used the wrong stress ratio.
    -   `slip_inversion_angelier()` did not search the full range of
        solutions.
    -   `stress_shape()` never returned a thrust regime, and
        `principal_fault()` gave the wrong sense for thrusts.
-   Stereonets and density:
    -   Kamb densities handle weights correctly, and the linear and square
        smoothing work.
    -   `assign_col()` colored by position instead of value.
    -   `slerp()` used the cosine of the angle instead of the angle.
    -   Great circles, small circles, and paths are cut exactly at the
        edge of the stereonet.

## Documentation and tests

-   Vignettes on orientation plots, statistics, regression, and
    paleostress corrected and extended, including comparisons of the
    density and the stress inversion methods.
-   New tests for density estimation, clustering, rotational symmetry,
    Q-Q plots, distributions, vector statistics, orientation tensors,
    inference and regression, and stress inversion.

# structr 0.2.2.9019 _18_11_2026_

-   Initial CRAN submission.
-   Error fix in `RGN_plot()`
-   New CI estimation for RGN method: The original interval was the
    standard error of the bootstrap mean, so it narrowed as you added
    resamples, which is not a measure of uncertainty in Wm. The new
    percentile interval spans the actual spread of the bootstrap
    estimates, and it handles θ error through per-clast classification
    probabilities instead of a hard 3° margin. Measurement error still
    isn’t in the interval itself, so the p_min sweep is what shows how
    sensitive the result is to that error.

# structr 0.1

-   Initial
