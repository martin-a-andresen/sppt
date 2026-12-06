#' Residential and commercial burglary in Vancouver, 2003-2025
#'
#' @description
#' Annual counts of residential burglary (break and enter, residential) and
#' commercial burglary (break and enter, commercial) in the City of
#' Vancouver, British Columbia, from 2003 to 2025, aggregated to 2021 Census
#' spatial units.
#'
#' * `vancouver_ct`: 127 census tracts.
#' * `vancouver_da`: 1,016 dissemination areas.
#'
#' Street segments with the same counts are in [vancouver_seg].
#'
#' Census tracts are coarse enough that most period comparisons have good
#' power, which makes `vancouver_ct` the better choice for examples and first
#' analyses. Dissemination areas show the fine-scale behaviour of the test,
#' including the low-power warnings.
#'
#' @format An `sf` object with polygon geometry in NAD83(CSRS) / UTM zone 10N
#'   and the following columns:
#' \describe{
#'   \item{`id`}{Integer. Sequential unit identifier, for use as
#'     `group_col`. It is not a Statistics Canada code.}
#'   \item{`BNER2003`, ..., `BNER2025`}{Integer. Residential burglaries in
#'     each year.}
#'   \item{`BNEC2003`, ..., `BNEC2025`}{Integer. Commercial burglaries in
#'     each year.}
#'   \item{`geometry`}{`sfc_MULTIPOLYGON` boundaries of the unit.}
#' }
#' `vancouver_ct` has 127 rows and `vancouver_da` has 1,016 rows.
#'
#' @source Crime counts: Vancouver Police Department open crime data,
#'   \url{https://geodash.vpd.ca/opendata/}. Boundaries: Statistics Canada,
#'   2021 Census boundary files,
#'   \url{https://www12.statcan.gc.ca/census-recensement/2021/geo/sip-pis/boundary-limites/index2021-eng.cfm}.
#'   Events were aggregated to the 2021 units by the package author.
#'
#' @examples
#' vancouver_ct
#' colSums(sf::st_drop_geometry(vancouver_ct)[, c("BNER2003", "BNER2025")])
#' plot(vancouver_ct["BNER2025"])
#'
#' @name vancouver
#' @aliases vancouver_ct vancouver_da
#' @keywords datasets
"vancouver_ct"

#' @rdname vancouver
"vancouver_da"

#' Residential and commercial burglary on Vancouver street segments,
#' 2003-2025
#'
#' @description
#' Annual counts of residential and commercial burglary in the City of
#' Vancouver, British Columbia, from 2003 to 2025, on 14,188 street segments:
#' the scale at which crime concentration, the rank envelope and nested Gini
#' coefficients are usually measured. Each segment carries the
#' dissemination area and census tract of [vancouver_da] and [vancouver_ct]
#' that contain it, so the segments can be nested in either.
#'
#' Most segments have no burglary in a given year, so unit-level tests are
#' low-powered at this scale (see [sppt()]); concentration metrics and the
#' cluster test are the natural analyses. Events are allocated in proportion
#' to segment length by default.
#'
#' @format An `sf` object with 14,188 rows, `LINESTRING` geometry in
#'   NAD83(CSRS) / UTM zone 10N (lengths in metres) and the columns
#' \describe{
#'   \item{`id`}{Integer. Sequential segment identifier, for use as
#'     `group_col`.}
#'   \item{`da`}{Integer. The `id` of the dissemination area in
#'     [vancouver_da] that contains the segment's midpoint.}
#'   \item{`ct`}{Integer. The `id` of the census tract in [vancouver_ct]
#'     that contains the segment's midpoint.}
#'   \item{`BNEC2003`, ..., `BNEC2025`}{Integer. Commercial burglaries in
#'     each year.}
#'   \item{`BNER2003`, ..., `BNER2025`}{Integer. Residential burglaries in
#'     each year.}
#'   \item{`geometry`}{`sfc_LINESTRING` segment.}
#' }
#' The midpoints of 97 segments (carrying 190 of the 125,041 events) lie
#' outside the bundled boundaries, at most about 650 m away; they take the
#' nearest dissemination area and census tract. The segment totals differ
#' slightly from those of [vancouver_da] (for example 6,886 against 6,874
#' residential burglaries in 2003) because the events were assigned to
#' segments and areas separately.
#'
#' @source Crime counts: Vancouver Police Department open crime data,
#'   \url{https://geodash.vpd.ca/opendata/}, assigned to street segments by
#'   the package author. Street segments: City of Vancouver Open Data
#'   Portal, \url{https://opendata.vancouver.ca/}.
#'
#' @examples
#' vancouver_seg
#' sum(vancouver_seg$BNER2025)
#' \donttest{
#' # Concentration at street segments, against random allocation by length
#' cc <- sppt_concentration(vancouver_seg, "BNEC2021", lorenz = FALSE,
#'                          seed = 1)
#' plot(cc, "envelope")
#' }
#' @seealso [vancouver_ct], [vancouver_da]
#' @keywords datasets
"vancouver_seg"
