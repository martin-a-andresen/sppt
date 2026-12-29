# sppt 2.0.0

Version 2.0.0 changes the method: unit-level p-values are now exact
permutation p-values (SPPT-p; Andresen 2027) rather than bootstrap
p-values. Code written for sppt 1.x gives different p-values, flags and S
index values when run unchanged. `method = "bootstrap"` reproduces the
p-values of sppt 1.x. Other defaults have also changed (below), and the
confidence tiers have been removed.

## Changes to defaults

* `sppt_longitudinal()` now uses `trend_type = "quadratic"` by default, as
  `sppt_series()` does; `trend_type = "linear"` gives the earlier default.
* The cluster test (`sppt()`, `sppt_clusters()`, and the cluster tests of
  `sppt_longitudinal()` and `sppt_series()`) no longer limits the number of
  clusters beyond chance to six: ceilings are computed up to the number of
  observed clusters (at least six), so larger maps can show more clusters.
  `sppt_clusters(max_clusters = 6)` gives the earlier limit. The clusters
  beyond chance are the k largest for the largest k whose tests for 1 to k
  all hold, and no ceiling is below two units.

* Unit-level p-values are now permutation p-values (`method =
  "permutation"`, the new default in `sppt()` and `sppt_longitudinal()`).
  Under the null hypothesis that both patterns come from one spatial
  process, the pattern labels of the pooled events are exchangeable, and
  each unit's count is hypergeometric given its pooled count and the two
  totals. P-values are computed exactly from that distribution, with no
  resampling, ordering outcomes by their distance from the expected count.
  The test remains valid when the two patterns differ greatly in size,
  where the bootstrap version flags too many units. Results differ from
  version 1.1.0.
* `pvalue_type = "auto"` (default) uses mid-p values (Lancaster 1961)
  without a multiple testing correction and exact p-values with one.
  `"mid"` and `"exact"` force either.
* Against a random distribution (or with `fix_base = TRUE`), each unit's
  count is tested exactly against its binomial distribution, in the same
  way.
* S_D is reported by default under permutation p-values in `sppt()` and
  for the first against the last period in `sppt_longitudinal()`
  (`similarity = NULL`): it is computed directly and quickly. It stays off
  by default with `method = "bootstrap"`, where it takes extra bootstraps,
  and is not computed with `compare = "counts"`.
* `sppt_longitudinal()` gains `calculate_ci` (default `FALSE`, as in
  `sppt()`). The bootstrap envelope results (the `_L` and `_U` columns,
  envelope indices, trends, trend tables and maps, and the band on the time
  plot) are produced only with `calculate_ci = TRUE`. By default, with
  permutation p-values, no bootstrap is run at all. With
  `method = "bootstrap"` and `calculate_ci = TRUE` the results of 1.1.0 are
  reproduced in full.
* `sppt_longitudinal()` progress messages say what the bootstrap samples
  are for (envelopes, p-values or both).
* The bootstrap p-values of version 1.1.0 remain available with
  `method = "bootstrap"`, which reproduces earlier results. They are
  calibrated only when the two patterns are of similar size, within about
  2:1.
* `B` now matters only for bootstrap p-values, confidence intervals and the
  envelopes of `sppt_longitudinal()`.

## New features

* New `sppt_series()`: the series SPPT, one exact test per
  unit over all periods of a series with no base period, conditional on the
  unit's total and the totals by period (a multivariate hypergeometric null
  on shares). The omnibus statistic is partitioned into linear, quadratic
  and residual parts, with a largest-residual statistic for simultaneous
  bands. With two periods it reproduces the permutation p-values of
  `sppt()`. The omnibus p-value is the test of change and the linear
  contrast the test of a trend. Busy units use the normal distribution for
  the contrasts (totals of 50 or more) and the chi-square for the omnibus
  and residual (500 or more, without a correction); the band is always
  exact or simulated. Monte Carlo mid-p values count ties at half weight.
  `correction` adjusts one combined p-value per unit: the statistic is the
  stronger of the omnibus and linear-contrast evidence, calibrated against
  the same exact or simulated null, so a steady trend that the omnibus
  misses (as for a share that falls while the totals fall) is not lost to
  the correction. Under a correction, units at the Monte Carlo floor are
  re-simulated until the floor is below the procedure's smallest
  threshold. Units are classed as stable, increasing
  or decreasing (linear, flattening or steepening), peak or dip (from the
  turning point of the fitted curve, anywhere inside the series), episode
  (a significant omnibus and band with one period carrying at least 60% of
  the omnibus statistic), stable but volatile, or no events.
  `trend_type = "linear"` reads only the linear contrast as a trend (no
  curves, peaks or dips), as in `sppt_longitudinal()`. The cluster test of
  `sppt()` (one-gap rule) is run on the map of increasing and decreasing
  units, and the map of classes (`create_maps = TRUE`; `sppt_map(x,
  "class")` or `plot(x, "class")`) outlines clusters of increasing units
  beyond chance solid and of decreasing units dashed. `plot()` draws
  units' series with the simultaneous band. `compare = "counts"` tests
  whether each unit's count, rather than its share, stayed constant
  (multinomial with equal probability in every period, given the unit's
  total), with the same classes, so that units changing in count during a
  study-area change can be found; with two periods it is the count test of
  `sppt()`.

* `sppt_longitudinal()` gains `Shape`, `Curve` and `Turning` (and `_p`
  versions): the shape of each unit's series from the turning point of the
  fitted quadratic, with peaks and dips anywhere in the series and curved
  trends labelled flattening or steepening. The `Trend` codes are unchanged,
  to reproduce earlier results. The cluster test is also run on the map of
  `Shape_p` (increasing against decreasing units; `Shape_p_cluster`), and
  the new `"p_shape"` map, which follows `trend_type`, outlines clusters of
  increasing units beyond chance solid and of decreasing units dashed.

* `sppt_longitudinal()` gains `correction`, as in `sppt()`: each period's
  p-values are adjusted across units (`pvalue_adj_<period>` columns), and
  units are flagged, and trends and shapes fitted, on the adjusted values.
  In the first against last comparison the S index and cluster test use
  the adjusted flags and the sameness test is not reported. `pvalue_type =
  "auto"` gives exact p-values under a correction, and `B = "auto"` raises
  `B` for bootstrap p-values.

* `citation("sppt")` and the help pages cite Andresen (2027),
  *Journal of Criminal Justice*, 108, Article 102802
  (doi:10.1016/j.jcrimjus.2026.102802, open access), for the permutation
  p-values, the sameness test, the degree of similarity, the cluster test
  and the expected power and FDR.

* The `sppt()` printout and `summary()` report the unit-level power and
  false discovery rate expected at the result's `lambda_min`, with their
  5th to 95th percentile ranges, if 25% of units truly differ. They come
  from simulations on 21 pairs of Vancouver property crime types over 55
  spatial layers (Andresen 2027) and are shown only for the
  simulated settings (`alpha` of 0.01, 0.05, 0.10 or 0.25; no correction,
  `"BH"` or `"BY"`; permutation or bootstrap p-values) and for
  `lambda_min` from 0.68 to 105. They are stored as element `expected` of
  the summary.
* New `sppt_expected()` returns the same values for any `lambda_min` and
  for 10%, 25% or 40% of units differing.
* Below the cluster test, the printout and `summary()` give a table of the
  size the k-th largest cluster needs to be beyond chance, for k = 1 to 6,
  beside the observed cluster sizes.

* `sppt(compare = "counts")` tests each unit for a change in its count
  rather than its share: given the unit's events in the two patterns, the
  test count is binomial with probability 1/2 under equal expected counts,
  with exact (mid-p by default) p-values. The sameness, arrangement and
  cluster tests and the maps work as for shares; S_D is not defined for
  counts and is not computed. Permutation p-values only.
* Calibrated sameness test. Under permutation p-values the probability
  that each unit is flagged by chance is known exactly, and the number
  flagged follows a Poisson-binomial distribution; `sppt_sameness()` gains
  a `flag_rates` argument for it. Units with too few events to reach
  `alpha` no longer make the test conservative.
* S_D under permutation p-values is computed directly: each flagged unit's
  count is changed by the smallest amount that raises its p-value above
  `alpha`, up to `floor(alpha * n)` units are left flagged, the pattern's
  total is kept, and the redistributed counts are tested again. The result
  is the same on every run. The report gives the share and number of
  events for both directions, the units left flagged and the S of the
  retest.
* `sppt()` runs the cluster test by default (`clusters = TRUE`,
  `cluster_rule`, `cluster_nsim`) and outlines clusters beyond chance on
  the p-value map: solid where the test pattern is higher, dashed where
  the base is higher. Every outlined unit is a flagged unit. Column
  `cluster_id` marks them, and the full test is in attribute
  `"sppt_clusters"`.
* `sppt_longitudinal()` compares the first and last periods with the
  calibrated sameness test, S_D and the cluster test, adds columns
  `<prefix>fl_dir` and `<prefix>fl_cluster`, and draws a new map,
  `"p_first_last"`. With `use_percentages = FALSE` the permutation test
  compares counts: given a unit's events in the two periods, the later
  count is binomial with probability 1/2 under equal expected counts.
* Crime concentration, rebuilt around one set of random allocations:
  * `sppt_concentration()` now reports, for each count column and layer,
    the Gini and generalized Gini, 50-X, 25-X and 5-X (Hipp and Kim 2017)
    with their generalized forms, and the rank envelope (`rank = TRUE`:
    the percentages of units above, below and within the envelope and of
    events above it), each with its expected value under random
    allocation, the 2.5th and 97.5th percentiles, a marginal value (the
    marginal Gini of Gao and Andresen 2025 and the marginal concentration
    of Chalfin et al. 2021) and a p-value, all from the same allocations.
    `alternative` gives one-sided (`"greater"`, default, or `"less"`) or
    two-sided p-values. The printed table notes when units are above the
    rank envelope but the marginal Gini is negative: they are then a
    departure from random (a more even pattern), not concentration, as is
    common for areas weighted by land area. Several count
    columns and layers (a named list) give a table for each combination,
    with footnoted sources. The regular and generalized Lorenz curves are
    drawn and stored. Allocation is in proportion to exposure by default.
  * `sppt_gini_local()` (formerly `sppt_gini_test()`) allocates in
    proportion to exposure by default; `random_by = "units"` reproduces
    Gao and Andresen (2025). It takes `alternative` too.
  * `sppt_gini_nested()`: nested Gini coefficients (O'Brien 2019), each
    nest against its own random allocation, with a marginal Gini, a
    p-value (one- or two-sided with `alternative`), an optional multiple
    testing correction (`R = "auto"` rises to match it) and a map of the
    nests, outlining those more and less concentrated than random.

* Fix: integer overflow with large counts. Permutation p-values, the
  sameness test and S_D failed (NA p-values, then an error) from about
  250,000 events per pattern, and the local Gini from about 650,000 events
  over 14,000 units, because integer totals were multiplied past R's
  integer range. These products are now computed as doubles; results that
  ran before are unchanged.
* `sppt_longitudinal()` with `calculate_ci = TRUE` or
  `method = "bootstrap"`: when a period's events times `B` exceed 10
  million, the bootstrap draws unit counts directly from the equivalent
  multinomial distribution instead of resampling events one by one, so
  large patterns no longer need gigabytes of memory. Smaller runs, and
  their seeded results, are unchanged.
* Rank envelope rows: "Events in excess of envelope" (renamed from "Events
  above rank envelope"; the excess over the upper bounds) and a new row,
  "Events in units above envelope" (all events in those units). Their
  expected values and p-values come from a second set of allocations, so
  that no allocation is tested against an envelope it helped to build.
  The table prints events per unit for each block, marks p-values at
  their smallest attainable value with `<=`, and lists the references
  cited in its notes. "Generalized" is spelled with a z throughout.
* New dataset `vancouver_seg`: the burglary counts of `vancouver_ct` and
  `vancouver_da` on 14,188 street segments, with each segment's
  dissemination area and census tract, for concentration analysis at the
  scale where it is usually done and for nesting segments in tracts.
* Line layers such as street segments: the arrangement and cluster tests of
  `sppt()` and `sppt_longitudinal()` now treat segments that touch as
  neighbours (they needed polygons before), and all maps draw line layers
  by colour.

## Removed

* `sppt_envelope()`, now part of `sppt_concentration()`, and
  `sppt_gini_test()`, renamed `sppt_gini_local()`. Neither was released
  on CRAN.
* Confidence tiers (column `confidence_tier`, the `"tiers"` map and the
  widespread-shift note) and the local Moran outlines (columns `moran_hh`,
  `moran_ll`, `moran_cluster`). The outlines could include units that
  were not flagged, and the tiers duplicated the cluster test with a
  second, unvalidated cluster definition. The arrangement test (global
  Moran's I) and the two-way verdict are unchanged.
* The advice to use `alpha = 0.01` instead of a correction at coarse
  scales. `alpha = 0.05` is recommended as a general default.

## Other changes

* Four vignettes: `vignette("sppt")` (two patterns, with sections on the
  maps and the bootstrap), `vignette("sppt_longitudinal")` (change against
  a base period), `vignette("sppt_series")` (all periods at once) and
  `vignette("concentration")` (crime concentration on street segments).
  The README has a table of which function answers which question.

* The low-power warnings and the power line of the report describe
  unit-level power and point to the clusters beyond chance.
* `pvalue` is stored to six significant digits rather than six decimal
  places, so small permutation p-values are kept.

# sppt 1.1.0

## Changes to defaults

* `conf_level` now defaults to 0.85 in `sppt()` and `sppt_longitudinal()`
  (was 0.683). Two marginal 85% intervals fail to overlap when the
  difference exceeds about 2.04 standard errors, which corresponds to a
  two-sample test at about `alpha = 0.05`, as in Andresen (2026). Results
  with `calculate_ci = TRUE`, and all envelope results of
  `sppt_longitudinal()`, differ from version 1.0.0. P-value results are
  unchanged.
* `B` now defaults to `"auto"` in `sppt()` and `sppt_longitudinal()`. The
  number of replicates is the largest of a minimum of 4999, enough for a
  Monte Carlo standard error at `alpha` of at most 10% of `alpha`, and,
  under a correction, enough for the most significant unit to survive it.
  At `alpha = 0.05` without a correction this is 4999, as before, so default
  results are unchanged. An integer can still be given.

## New features

* Crime concentration functions:
  * `sppt_gini()`: the Gini and generalized Gini coefficients (Bernasco and
    Steenbeek 2017), unbiased by default as in lorenzgini, with a bootstrap
    interval;
    written from the formulas of the lorenzgini package, whose documented
    values it reproduces.
  * `sppt_lorenz()`: the Lorenz curve, with the constrained line of
    equality when there are fewer events than units.
  * `sppt_concentration()`: Gini, generalized Gini and the share of units
    holding 50 and 25 per cent of events (Weisburd 2015), also generalized
    (Andresen and Weisburd 2026). The unit that crosses the share is
    counted.
  * `sppt_gini_test()`: the generalized Gini against random allocation,
    with the expected value, envelope, marginal generalized Gini, marginal
    crime concentration (Chalfin et al. 2021), and the local envelope with
    its dissimilarity, concentration and dispersion indices (Gao and
    Andresen 2025). Every unit has equal probability by default, as in the
    paper; `random_by` can weight by area, length or a column such as
    population. With `unbiased = FALSE` it reproduces the published code.
    Print and map methods.
  * `sppt_envelope()`: the rank envelope, comparing the sorted counts with
    the same ranks under random allocation in proportion to exposure, as in
    `sppt()`. Print and plot methods.
* `sppt()` assigns each flagged unit a confidence tier (`confidence_tier`):
  core (inside a local Moran cluster), edge (bordering a core unit with the
  same sign) or outside. Tier counts are printed and stored in the summary,
  and a new tier map is available as `sppt_map(res, "tiers")`.
* `sppt()` notes a widespread shift (most flagged units share one direction
  and lie outside any cluster) and adds it to the two-way verdict.
* New degree of similarity, S_D: one minus the smallest share of events
  that would have to be redistributed within one pattern for a retest of
  the two patterns to give S >= 1 - alpha with probability 0.95. It is
  found for both directions (moving the base, and moving the test) and
  S_D uses the smaller; the report gives the share and number of events for
  both. Units are moved inside their bootstrap intervals with a margin,
  the intervals are recomputed at the moved shares, the retest probability
  follows from each unit's binomial chance of being flagged, and the
  margin is found by bisection. It takes extra bootstraps, so it is off by
  default: `sppt(similarity = TRUE)`, or `sppt_similarity()` on an existing
  result. S tests sameness; S_D measures how similar two patterns are.
* `sppt()` tests a single pattern against a random distribution:
  `count_col = "BNER2021"` or `c("random", "BNER2021")` compares the column
  with random allocations of its own total to the units, in proportion to
  each unit's exposure: area for polygons, length for lines such as street
  segments (`random_by = "exposure"`, the default). `random_by = "units"`
  gives equal probability per unit; naming a numeric column uses it as the
  exposure.
  The test is a Monte Carlo test against the random envelope, and all the
  usual output follows (S and sameness, S_D, arrangement, tiers, maps).
* `sppt_longitudinal()` compares the first and last periods as two
  patterns: robust S with its sameness test (new argument `sameness_tau`),
  and, with `similarity = TRUE`, S_D, printed in the report and `summary()`
  and stored as `attr(x, "first_last")`.
* New `sppt_clusters()` tests clusters of flagged units against the
  clusters that false positives alone produce on the same map, under the
  one-gap or contiguous rule. Clusters are built within each direction of
  difference by default; `direction = FALSE` reproduces the published
  reference values.
* `sppt()` gains `correction` for multiple testing corrections (methods of
  `p.adjust()`; `"BY"` controls the false discovery rate under any
  dependence). Raw p-values stay in `pvalue` and adjusted ones go in
  `pvalue_adj`; units are flagged on the adjusted values and the sameness
  test is not reported under a correction.
* Large numbers of replicates are computed in blocks, so memory no longer
  grows with `B` (without `calculate_ci`). Results are the same as the
  single-matrix calculation.
* `plot()` methods for `sppt()` and `sppt_longitudinal()` results.
* `sppt_longitudinal()` results now have class `sppt_long_result`, with
  `summary()` and `print()` methods.

## Bug fixes

* In `sppt_longitudinal()`, the p-value average index
  (`max_overlap_proportion_p`, and the S-index average built on it) and
  `prop_sig_p` are now shares of the T - 1 test periods. Version 1.0.0
  divided by all T periods, counting the base period, which is never
  compared with itself, as non-significant. The average index was therefore
  slightly too high, by the share of test periods that differ divided by T:
  with 23 periods, an average of 0.809 becomes about 0.800.

* Local Moran outlines now require the matching sign: a unit is outlined
  as "test > base" only if its difference is positive, and as
  "base > test" only if it is negative. Local Moran classifies around the
  mean of the signed surface, so in one-sided comparisons version 1.0.0
  could outline units under the wrong direction.

## Other changes

* With `calculate_ci = TRUE`, `sppt()` notes when at least 20% of eligible
  units have no events in one pattern. There that pattern's interval is
  [0, 0], so non-overlap needs only about 1.44 standard errors of the other
  pattern, and overlap flags far more units than the p-values.
* `sppt_sameness()` results have a print method.

* Cluster outlines on the maps are drawn as one dissolved boundary per
  direction, with lighter unit borders, so clusters read at fine scales.
* The decision tier text follows the current guidance: `alpha = 0.01` for
  false discovery priority only at coarse scales (`lambda_min` above
  roughly 10 to 15).
* Help pages note where the implementation differs from the published
  descriptions of the method.
* Console reports and `summary()` output are wrapped to fit 70 columns, and
  the two-way verdict is printed in summaries.
* A failed arrangement test now gives a warning rather than a message, so
  missing tiers cannot pass unnoticed.
* `title = FALSE` in `sppt_map()` and `plot()` removes the subtitle as well
  as the title.

# sppt 1.0.0

* Initial CRAN release.
* `sppt()`: two-pattern test with bounded Monte Carlo bootstrap p-values,
  optional marginal confidence interval overlap, the robust S index with a
  sameness test, and an arrangement test on the signed evidence surface.
* `sppt_longitudinal()`: longitudinal extension with envelope and p-value
  stability, trend classification and Jenks trend tables.
* `sppt_sameness()`: sameness test for a robust S index.
* `sppt_map()`: redraw any map with a chosen legend, north arrow and scale
  bar layout.
* Data: `vancouver_ct` and `vancouver_da`, residential and commercial
  burglary in Vancouver, 2003-2025.
