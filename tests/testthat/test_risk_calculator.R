library(testthat)
library(terra)

source("../../R/distribution.R")
source("../../R/risk_calculator.R")

# ── Helpers ────────────────────────────────────────────────────────────────────

# Build a minimal SpatRaster from a matrix (no CRS needed for unit tests)
make_raster <- function(mat, nlayers = 1L) {
  r <- terra::rast(nrows = 3L, ncols = 3L, xmin = 0, xmax = 3, ymin = 0, ymax = 3)
  terra::values(r) <- as.numeric(mat)
  if (nlayers > 1L) r <- terra::rast(replicate(nlayers, r, simplify = FALSE))
  r
}

# 3×3 raster filled with a constant
const_raster <- function(val, nlayers = 1L) {
  make_raster(matrix(val, 3L, 3L), nlayers)
}

# Minimal ActuarialConfig stub
stub_config <- list(
  probability_limits = c(lim_inf = 0.25, lim_int = 0.75, lim_sup = 1.0),
  intensity_levels   = c(0.05, 0.15, 0.31, 0.42),
  threat_type        = "Def"
)

# Minimal RasterProcessor stub — extract_pixel returns preset values
make_stub_processor <- function(pixel_val = 0.5) {
  coords_df <- data.frame(
    x = c(0.5, 1.5, 2.5, 0.5, 1.5, 2.5, 0.5, 1.5, 2.5),
    y = c(2.5, 2.5, 2.5, 1.5, 1.5, 1.5, 0.5, 0.5, 0.5)
  )
  list(
    extract_pixel      = function(stack, lon, lat) rep(pixel_val, terra::nlyr(stack)),
    pixel_coordinates  = function(r) coords_df
  )
}

# Build a RiskCalculator using stubs
make_calculator <- function(pixel_val = 0.5) {
  processor <- make_stub_processor(pixel_val)
  selector  <- DistributionSelector$new(stub_config$probability_limits)

  calc <- RiskCalculator$new(config = stub_config, processor = processor)

  # Inject the stub processor and selector directly into private (for unit tests)
  calc$.__enclos_env__$private$.processor <- processor
  calc$.__enclos_env__$private$.selector  <- selector
  calc
}

# ── pure_risk_rate ─────────────────────────────────────────────────────────────

test_that("pure_risk_rate produces single-layer output", {
  calc   <- make_calculator()
  threat <- const_raster(0.4, nlayers = 4L)
  vuln   <- const_raster(0.2, nlayers = 4L)
  tpr    <- calc$pure_risk_rate(threat, vuln)
  expect_equal(terra::nlyr(tpr), 1L)
})

test_that("pure_risk_rate = sum(threat_i * vuln_i) elementwise", {
  calc    <- make_calculator()
  threat  <- const_raster(0.5, nlayers = 4L)
  vuln    <- const_raster(0.3, nlayers = 4L)
  tpr     <- calc$pure_risk_rate(threat, vuln)
  # Each layer: 0.5 * 0.3 = 0.15; sum over 4 layers = 0.60
  expect_equal(unique(as.numeric(terra::values(tpr))), 0.6, tolerance = 1e-8)
})

# ── pure_risk_premium ──────────────────────────────────────────────────────────

test_that("pure_risk_premium returns 2-layer raster named PPR and TPR", {
  calc     <- make_calculator()
  tpr      <- const_raster(0.2)
  exposure <- const_raster(1000)
  ppr      <- calc$pure_risk_premium(tpr, exposure)
  expect_equal(terra::nlyr(ppr), 2L)
  expect_equal(names(ppr), c("PPR", "TPR"))
})

test_that("pure_risk_premium values are rounded to 3 decimal places", {
  calc     <- make_calculator()
  tpr      <- const_raster(1 / 3)   # 0.333...
  exposure <- const_raster(1)
  ppr      <- calc$pure_risk_premium(tpr, exposure)
  ppr_vals <- unique(as.numeric(terra::values(ppr[[1L]])))
  expect_equal(ppr_vals, round(1/3, 3L))
})

# ── layer_maxima ───────────────────────────────────────────────────────────────

test_that("layer_maxima returns one value per layer", {
  calc  <- make_calculator()
  stack <- const_raster(0.5, nlayers = 5L)
  maxes <- calc$layer_maxima(stack)
  expect_length(maxes, 5L)
})

test_that("layer_maxima excludes zero and NA", {
  calc <- make_calculator()
  r1   <- make_raster(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, 0), 3L, 3L))  # all zero
  r2   <- make_raster(matrix(c(0.5, NA, 0.3, 0.4, 0.2, 0.6, 0.7, 0.1, 0.8), 3L, 3L))
  stack <- c(r1, r2)
  maxes <- calc$layer_maxima(stack)
  expect_length(maxes, 1L)  # only r2 has positive non-NA max
  expect_equal(maxes, 0.8, tolerance = 1e-6)
})

# ── exceedance_points ──────────────────────────────────────────────────────────

test_that("exceedance_points returns 7 values", {
  calc  <- make_calculator()
  amax  <- runif(30, 0.2, 0.9)
  pts   <- calc$exceedance_points(amax)
  expect_length(pts, 7L)
})

test_that("exceedance_points are monotone increasing", {
  calc <- make_calculator()
  amax <- runif(50, 0.1, 0.8)
  pts  <- calc$exceedance_points(amax)
  expect_true(all(diff(pts) > 0))
})

test_that("first exceedance point equals the mean of amax", {
  calc <- make_calculator()
  amax <- c(0.2, 0.4, 0.6, 0.8)
  pts  <- calc$exceedance_points(amax)
  expect_equal(pts[1L], mean(amax), tolerance = 1e-10)
})

# ── probable_maximum_loss ──────────────────────────────────────────────────────

test_that("probable_maximum_loss returns monetary and percentage keys", {
  calc     <- make_calculator()
  exposure <- const_raster(1000)
  pml      <- calc$probable_maximum_loss(
    exceedance_prob = 0.1,
    max_vuln        = 0.8,
    exposure        = exposure
  )
  expect_named(pml, c("monetary", "percentage"))
})

test_that("PML monetary = exceedance_prob * max_vuln * max_exposure", {
  calc     <- make_calculator()
  exposure <- const_raster(500)
  pml      <- calc$probable_maximum_loss(0.2, 0.5, exposure)
  expect_equal(pml$monetary,   round(0.2 * 0.5 * 500, 2L))
  expect_equal(pml$percentage, round(0.2 * 0.5 * 100, 2L))
})

# ── vuln_matrices ──────────────────────────────────────────────────────────────

test_that("vuln_matrices returns 4 data.frames when pml = FALSE", {
  calc       <- make_calculator(pixel_val = 0.6)
  dummy_stack <- const_raster(0.6, nlayers = 10L)
  coords     <- data.frame(x = c(0.5, 1.5), y = c(0.5, 1.5))
  result     <- calc$vuln_matrices(coords, dummy_stack, pml = FALSE)
  expect_length(result, 4L)
  expect_true(all(vapply(result, is.data.frame, logical(1L))))
})

test_that("vuln_matrices with pml = TRUE returns scalar", {
  calc       <- make_calculator(pixel_val = 0.6)
  dummy_stack <- const_raster(0.6, nlayers = 10L)
  coords     <- data.frame(x = c(0.5, 1.5), y = c(0.5, 1.5))
  result     <- calc$vuln_matrices(coords, dummy_stack, pml = TRUE)
  expect_true(is.numeric(result))
  expect_length(result, 1L)
})

# ── matrices_to_raster ─────────────────────────────────────────────────────────

test_that("matrices_to_raster produces 4-layer SpatRaster", {
  calc   <- make_calculator()
  coords <- data.frame(x = c(0.5, 1.5, 2.5), y = c(0.5, 1.5, 2.5))
  mats   <- lapply(1:4, function(i) cbind(coords, value = i * 0.1))
  result <- calc$matrices_to_raster(mats)
  expect_equal(terra::nlyr(result), 4L)
})

test_that("matrices_to_raster errors on wrong list length", {
  calc   <- make_calculator()
  coords <- data.frame(x = 0.5, y = 0.5)
  mats   <- lapply(1:3, function(i) cbind(coords, value = 0.1))
  expect_error(calc$matrices_to_raster(mats), "exactly 4")
})
