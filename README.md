# sppt

Spatial point pattern test for areal data.

`sppt` compares spatial distributions of events aggregated to areal units,
such as crimes counted by census tract.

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
* `sppt_longitudinal()` compares every period of a time series with the
  first and classifies each unit's trajectory.
* `sppt_sameness()` tests an S index against sameness.
* `sppt_map()` redraws the maps from either analysis with a chosen layout.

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
install.packages("sppt")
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
```

See `vignette("sppt")` and `vignette("sppt_longitudinal")`.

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
