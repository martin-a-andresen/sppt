# Builds data/vancouver_seg.rda from the author's street segment layer
# (segments_final_clean_rebuilt_propcrime.gpkg, exported with segment_id and
# the BNER_ / BNEC_ columns as sppt_segments_export.gpkg).
library(sf)
src <- Sys.getenv("SPPT_SEGMENTS", "sppt_segments_export.gpkg")
s <- st_read(src, quiet = TRUE)
load("data/vancouver_da.rda"); load("data/vancouver_ct.rda")
s <- st_transform(s, st_crs(vancouver_ct))
st_geometry(s) <- "geometry"

# Each segment's DA and CT: the unit containing its midpoint
mid <- st_line_sample(st_geometry(s), sample = 0.5)
mid <- st_cast(mid, "POINT")
first_hit <- function(units) {
  h <- st_intersects(mid, units)
  units$id[vapply(h, function(i) if (length(i)) i[1L] else NA_integer_, 1L)]
}
da <- first_hit(vancouver_da)
ct <- first_hit(vancouver_ct)
# a midpoint just outside the boundary (on the shoreline, say): nearest unit
fix <- function(ids, units) {
  miss <- which(is.na(ids))
  if (length(miss))
    ids[miss] <- units$id[st_nearest_feature(mid[miss], units)]
  ids
}
da_miss <- sum(is.na(da)); ct_miss <- sum(is.na(ct))
da <- fix(da, vancouver_da); ct <- fix(ct, vancouver_ct)

x <- st_drop_geometry(s)
yrs <- 2003:2025
cnt <- lapply(c("BNEC", "BNER"), function(cr)
  stats::setNames(lapply(yrs, function(y) as.integer(x[[paste0(cr, "_", y)]])),
                  paste0(cr, yrs)))
vancouver_seg <- st_sf(
  data.frame(id = seq_len(nrow(s)), da = as.integer(da), ct = as.integer(ct),
             do.call(c, cnt)),
  geometry = st_geometry(s))
attr(vancouver_seg, "missing_midpoints") <- c(da = da_miss, ct = ct_miss)
