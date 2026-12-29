# sppt

Spatial point pattern test for areal data.

`sppt` compares spatial distributions of events aggregated to areal units,
such as crimes counted by census tract, dissemination area or street
segment, and measures how concentrated they are.

## Which function?

| Question | Function | Vignette |
|---|---|---|
| Are two patterns distributed the same way, and where do they differ? | `sppt()` | `vignette("sppt")` |
| Is one pattern distributed at random (by area, length or another exposure)? | `sppt()` with one column | `vignette("sppt")` |
| Where and when did a time series depart from its first period? | `sppt_longitudinal()` | `vignette("sppt_longitudinal")` |
| Did each unit's share stay constant over all periods at once? | `sppt_series()` | `vignette("sppt_series")` |
| How concentrated are the events, compared with random allocation? | `sppt_concentration()`, `sppt_gini_local()`, `sppt_gini_nested()` | `vignette("concentration")` |

## Functions

* `sppt()` compares two patterns unit by unit with exact permutation
  p-values, and summarises the map with the robust S index, a sameness
  test, a test of the spatial arrangement of the differences and a test of
  whether clusters of flagged units are larger than false positives alone
  would produce; clusters beyond chance are outlined on the p-value map.
  The bootstrap p-values of versions 1.x remain available
  with `method = "bootstrap"`. Give a single column to test it against a
  random distribution.
* `sppt_clusters()` runs the cluster test with other settings.
* `sppt_similarity()` returns the degree of similarity S_D: the smallest
  share of events that would have to move for the patterns to test as the
  same.
* `sppt_expected()` gives the unit-level power and false discovery rate
  expected at a given `lambda_min`, to help choose a spatial scale.
* `sppt_longitudinal()` compares every period of a time series with the
  first, classifies each unit's trajectory (stable, increasing,
  decreasing, peak, dip or volatile) and tests whether increasing and
  decreasing units cluster beyond chance.
* `sppt_series()` tests each unit over all periods at once, with no base
  period, classifies the shape of its series and maps the classes with
  clusters beyond chance outlined.
* `sppt_sameness()` tests an S index against sameness.
* `sppt_map()` redraws the maps of any of these analyses with a chosen
  layout.

Crime concentration:

* `sppt_concentration()` gives the standard crime concentration metrics,
  each against random allocation (expected value, envelope, marginal value
  and one- or two-sided p-value): the Gini and generalized Gini; 50-X, 25-X and 5-X
  with their generalized forms; and the rank envelope. It takes several
  count columns and spatial scales at once and draws the Lorenz curves.
* `sppt_gini_local()` tests the generalized Gini against random
  allocation and maps the units driving the result (Gao and Andresen 2025).
* `sppt_gini_nested()` measures concentration within each higher-level
  unit, such as street segments within neighbourhoods (O'Brien 2019), each
  nest against its own random allocation, and maps it.
* `sppt_gini()` and `sppt_lorenz()` give the Gini with a bootstrap
  interval and the Lorenz curve of a single vector of counts.

## Installation

```r
install.packages("sppt")                              # CRAN release
remotes::install_github("martin-a-andresen/sppt")     # development version
```

## Example

```r
library(sppt)

res <- sppt(vancouver_ct, group_col = "id",
            count_col = c("BNER2003", "BNER2025"), seed = 42)
summary(res)
plot(res, "pvalue", legend_position = "right")
sppt_clusters(res)

long <- sppt_longitudinal(vancouver_ct, group_col = "id",
                          count_col = paste0("BNER", 2003:2025), seed = 42)
series <- sppt_series(vancouver_ct, group_col = "id",
                      count_col = paste0("BNER", 2003:2025), seed = 42)
cc <- sppt_concentration(vancouver_seg, "BNEC2021", seed = 42)
```

## References

Andresen, M.A. (2009). Testing for similarity in area-based spatial patterns:
A nonparametric Monte Carlo approach. *Applied Geography*, 29(3), 333-345.
<https://doi.org/10.1016/j.apgeog.2008.12.004>

Andresen, M.A. (2016). An area-based nonparametric spatial point pattern
test: The test, its applications, and the future. *Methodological
Innovations*, 9, Article 12. <https://doi.org/10.1177/2059799116630659>

Andresen, M.A. (2026). Testing longitudinal change in spatial distributions
and patterns: An extension of the spatial point pattern test. *Annals of the
American Association of Geographers*, in press.
<https://doi.org/10.1080/24694452.2026.2733304>

Andresen, M.A. (2027). Properties of the spatial point pattern test:
Unit-level performance, error geography, and cluster-level inference across
scales. *Journal of Criminal Justice*, 108, Article 102802.
<https://doi.org/10.1016/j.jcrimjus.2026.102802> (open access)
