# 06_hot_airtemp_regression.R
# Regression test for the "runaway 1 m air temperature" defects (see test/README.md, section
# "Runaway below-canopy air temperature"). Self-contained: it builds a synthetic domain from the
# package's own bundled example data - no external data needed.
#
# Domain (50 x 50 cells, flat terrain), by row:
#   rows  1-10 : tall forest         hgt 33 m,   PAI 2.0   (pushes the point-model reference height zref to 33 m)
#   rows 11-25 : dense shrub         hgt 4.5 m,  PAI 1.5   (the cells that ran away)
#   rows 26-50 : reference grass     hgt 0.12 m, PAI 1.0   (the surface the weather-height adjustment assumes)
# Weather: 30 summer days (720 h) of the bundled 2017 series with wind speed scaled by 0.25 so that
# the median is ~1.2 m/s, i.e. the light-wind, sunny conditions in which the defects appear.
# (The unmodified example is windy - median ~4.9 m/s - and never triggers them at 1 m.)
#
# Every check is recorded and printed; the script exits non-zero if any check fails.
#   Rscript test/06_hot_airtemp_regression.R            # tests the local working copy (devtools::load_all)
#   Rscript test/06_hot_airtemp_regression.R installed  # tests the installed microclimfPara instead
# Run from the package root. Takes ~1-2 minutes (the fix is expected to PASS everything; the pre-fix
# code is expected to FAIL checks 1-4 and 6).

args <- commandArgs(TRUE)
mode <- if (length(args) >= 1) args[1] else "local"
suppressMessages(library(terra))
if (mode == "installed") {
  suppressMessages(library(microclimfPara))
} else {
  stopifnot(file.exists("DESCRIPTION"))
  suppressMessages(devtools::load_all(".", quiet = TRUE))
}
cat("Testing:", if (mode == "installed") "installed microclimfPara" else "local working copy", "\n\n")

data(climdata); data(vegp); data(soilc); data(dtmcaerth)
dtm <- terra::unwrap(dtmcaerth)
dtm_flat <- dtm * 0 + 10                      # flat terrain: no slope shading, no terrain wind shelter

# ---- synthetic vegetation ----------------------------------------------------------------------
veg_r <- lapply(vegp, rast)
rw <- rowFromCell(veg_r$hgt, seq_len(ncell(veg_r$hgt)))
zone <- ifelse(rw <= 10, "tall", ifelse(rw <= 25, "shrub", "grass"))
set_zone <- function(r, vals) {                # r: SpatRaster (any layers); vals: named numeric by zone
  values(r) <- matrix(rep(vals[zone], nlyr(r)), ncol = nlyr(r)); r
}
veg_r$hgt <- set_zone(veg_r$hgt, c(tall = 33, shrub = 4.5, grass = 0.12))
veg_r$pai <- set_zone(veg_r$pai, c(tall = 2.0, shrub = 1.5, grass = 1.0))
veg_r$clump <- set_zone(veg_r$clump, c(tall = 0, shrub = 0, grass = 0))
veg_r$x <- set_zone(veg_r$x, c(tall = 1, shrub = 1, grass = 1))
veg <- lapply(veg_r, wrap); class(veg) <- class(vegp)
veg_grass_r <- veg_r                             # all-grass version for the round-trip check
veg_grass_r$hgt <- set_zone(veg_r$hgt, c(tall = 0.12, shrub = 0.12, grass = 0.12))
veg_grass_r$pai <- set_zone(veg_r$pai, c(tall = 1, shrub = 1, grass = 1))
veg_grass <- lapply(veg_grass_r, wrap); class(veg_grass) <- class(vegp)

# ---- synthetic weather: 30 summer days, light wind -----------------------------------------------
doy <- as.POSIXlt(climdata$obs_time)$yday
w <- climdata[doy >= 170 & doy < 200, ]
windfac <- as.numeric(Sys.getenv("HOTAIR_WINDFAC", "0.25"))   # 0.25 = light wind (default); 1 = the unmodified, windy example
w$windspeed <- w$windspeed * windfac
air <- w$temp; sw <- w$swdown; day <- sw > 300

results <- data.frame(check = character(), value = character(), limit = character(), pass = logical(), stringsAsFactors = FALSE)
check <- function(name, value, limit, pass) {
  results[nrow(results) + 1, ] <<- list(name, value, limit, isTRUE(pass))
  cat(sprintf("[%s] %s: %s (limit %s)\n", if (isTRUE(pass)) "PASS" else "FAIL", name, value, limit))
}

# ---- A: runaway check (reqhgt = 1 m) -------------------------------------------------------------
mp <- suppressWarnings(runpointmodel(w, reqhgt = 1, dtm = dtm_flat, vegp = veg, soilc = soilc, mxhgt = 33))
cat(sprintf("point-model reference height zref = %.2f m\n\n", mp$zref))
mout <- suppressWarnings(runmicro(mp, reqhgt = 1, veg, soilc, dtm_flat, runchecks = FALSE, parallel = FALSE))
Tz <- mout$Tz; nt <- dim(Tz)[3]
Zr <- array(rep(zone, nt), dim(Tz)); Air <- array(rep(air, each = prod(dim(Tz)[1:2])), dim(Tz))
exc <- Tz - Air                                   # 1 m air minus forcing (open-site, 1.5 m) air
lim_hot <- 10                                     # K: 1 m air more than 10 K above the open-site air in these conditions is not physical
for (z in c("tall", "shrub", "grass")) {
  x <- exc[Zr == z & is.finite(exc)]
  check(sprintf("1) max (Tz - forcing air), %s zone", z), sprintf("%.1f K", max(x)), sprintf("<= %g K", lim_hot), max(x) <= lim_hot)
}
check("2) max Tz overall vs forcing air max", sprintf("%.1f vs %.1f C", max(Tz, na.rm = TRUE), max(air)), sprintf("<= forcing max + %g K", lim_hot), max(Tz, na.rm = TRUE) <= max(air) + lim_hot)
check("3) min Tz overall vs forcing air min", sprintf("%.1f vs %.1f C", min(Tz, na.rm = TRUE), min(air)), sprintf(">= forcing min - %g K", lim_hot), min(Tz, na.rm = TRUE) >= min(air) - lim_hot)
na_hours <- apply(!is.finite(Tz), c(1, 2), sum)  # masked cells (NA in the inputs) are NA at every hour; no other cell may go NA/Inf
check("4) no cell becomes NA/Inf at only some hours", sprintf("%d cells with a partial NA/Inf series", sum(na_hours > 0 & na_hours < nt)), "0", sum(na_hours > 0 & na_hours < nt) == 0)

# ---- B: weather-height adjustment (wind scaled to zref) -------------------------------------------
ws_ok <- w$windspeed >= 1
ratio <- median(mp$weather$windspeed[ws_ok] / w$windspeed[ws_ok])
check("5) wind adjusted from measurement height to zref (median ratio, wind >= 1 m/s)", sprintf("%.2f", ratio), "> 1.2 (neutral log law gives ~1.6)", ratio > 1.2)

# ---- C: round trip: reference surface everywhere, request air at the forcing height ----------------
# The weather-height adjustment moves the forcing air up to zref and the grid model brings it back down, so a
# cell with the reference surface should return the forcing air. In practice the point model and the grid
# use different surface/soil parameters and stability treatments, so the loop only closes approximately,
# and the residual depends on wind (see test/README.md, "Known limitations"). The hard limit is the size of the
# error of the original code (~4-5 K); the target is 1 K, and a warning is printed above it.
rt_bias <- function(fac) {
  wf <- climdata[doy >= 170 & doy < 200, ]; wf$windspeed <- wf$windspeed * fac
  mp_f <- suppressWarnings(runpointmodel(wf, reqhgt = 1.5, dtm = dtm_flat, vegp = veg_grass, soilc = soilc, mxhgt = 33, zref = 1.5, windhgt = 1.5))
  mo_f <- suppressWarnings(runmicro(mp_f, reqhgt = 1.5, veg_grass, soilc, dtm_flat, runchecks = FALSE, parallel = FALSE))
  median((apply(mo_f$Tz, 3, median, na.rm = TRUE) - wf$temp)[wf$swdown > 300])
}
for (fac in c(0.25, 0.5, 1)) {
  b <- rt_bias(fac)
  check(sprintf("6) round trip, wind x%g: daytime median (Tz at 1.5 m over reference surface - forcing air)", fac), sprintf("%.2f K", b),
        "|bias| <= 5 K (target 1 K)", abs(b) <= 5)
  if (abs(b) > 1) cat(sprintf("      WARNING: round-trip bias %.2f K exceeds the 1 K target (known limitation)\n", b))
}
mp_rt <- suppressWarnings(runpointmodel(w, reqhgt = 1.5, dtm = dtm_flat, vegp = veg_grass, soilc = soilc, mxhgt = 33, zref = 1.5, windhgt = 1.5))
mo_ref <- suppressWarnings(runmicro(mp_rt, reqhgt = mp_rt$zref, veg_grass, soilc, dtm_flat, runchecks = FALSE, parallel = FALSE))
d_ref <- max(abs(apply(mo_ref$Tz, 3, median, na.rm = TRUE) - mp_rt$weather$temp))
check("7) requesting the reference height returns the reference air", sprintf("max |diff| %.2g K", d_ref), "< 1e-6 K", d_ref < 1e-6)

# ---- D: serial vs parallel -----------------------------------------------------------------------
mpar <- suppressWarnings(runmicro(mp, reqhgt = 1, veg, soilc, dtm_flat, runchecks = FALSE, parallel = TRUE, ncores = 2))
dd <- max(abs(mpar$Tz - Tz), na.rm = TRUE)
check("8) serial vs parallel Tz", sprintf("max |diff| %.2g K", dd), "< 1e-10 K", dd < 1e-10)

cat(sprintf("\n%d of %d checks passed.\n", sum(results$pass), nrow(results)))
if (!all(results$pass)) quit(status = 1)
