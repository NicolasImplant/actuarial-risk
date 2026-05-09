library(R6)
library(terra)
library(rjson)

#' @title RiskCalculator
#'
#' @description
#' Implements the actuarial risk model:
#'
#' \deqn{TPR = \sum_{i=1}^{4} P(A_i) \cdot V(A_i)}
#' \deqn{PPR = TPR \times \text{Exposición}}
#'
#' And the Loss Exceedance Curve (Curva de Excedencia de Pérdidas):
#' \deqn{A_e^k = \mu_{A_{max}} + k \cdot \sigma_{A_{max}}, \quad k \in \{0, 0.5, \ldots, 3\}}
#' \deqn{PE(A_e^k) = P(A_{max} > A_e^k)}
#' \deqn{PML_{\$}(A_e^k) = F(A_e^k) \cdot V_{max} \cdot E_{max}}
#'
#' Where:
#' \itemize{
#'   \item \eqn{P(A_i)}: probability of threat in severity category i.
#'   \item \eqn{V(A_i)}: vulnerability weighted by intensity level i.
#'   \item \eqn{A_{max}}: maximum observed threat value per historical layer.
#'   \item \eqn{V_{max}}: reference vulnerability (sd + max of pixel series).
#'   \item \eqn{E_{max}}: maximum monetary exposure in the municipality.
#' }
RiskCalculator <- R6::R6Class(
  classname = "RiskCalculator",

  private = list(
    .config    = NULL,
    .processor = NULL,
    .selector  = NULL,

    # ── Pixel-level helpers ────────────────────────────────────────────────────

    # Reference vulnerability for a pixel series: sd + max.
    # Acts as a conservative upper-bound estimator combining central dispersion
    # and the observed maximum loss potential.
    vuln_reference = function(data) {
      if (length(data) == 0L) return(0)
      val <- sd(data, na.rm = TRUE) + max(data, na.rm = TRUE)
      if (is.na(val)) 0 else val
    },

    # Returns category probability vector (length 4) for one pixel,
    # dispatching to StudentDist for wind threat.
    pixel_threat_probs = function(lon, lat, stack, threat_type) {
      data <- private$.processor$extract_pixel(stack, lon, lat)
      if (length(data) < 1L) return(NULL)

      if (threat_type == "Vie") {
        StudentDist$new()$fit(data)$category_probabilities(
          private$.config$probability_limits
        )
      } else {
        private$.selector$category_probabilities(data)
      }
    },

    pixel_vuln_ref = function(lon, lat, stack) {
      data <- private$.processor$extract_pixel(stack, lon, lat)
      private$vuln_reference(data)
    }
  ),

  public = list(
    #' @param config \code{ActuarialConfig} instance.
    #' @param processor \code{RasterProcessor} instance.
    initialize = function(config, processor) {
      private$.config    <- config
      private$.processor <- processor
      private$.selector  <- DistributionSelector$new(config$probability_limits)
    },

    # ── Threat probability matrices ────────────────────────────────────────────

    #' @description Build per-pixel probability matrices for all four threat
    #'   severity categories.
    #'
    #' For each pixel in \code{coords}, the time series of threat values across
    #' all stack layers is fitted to the best distribution (or Student-t for
    #' wind), and the resulting probability mass in each category is stored.
    #'
    #' @param coords data.frame with columns \code{x}, \code{y}.
    #' @param threat_stack \code{SpatRaster} of historical threat layers.
    #' @param threat_type Character. "Def", "Exc", or "Vie".
    #' @return List of 4 data.frames (x, y, value), one per severity category.
    threat_matrices = function(coords, threat_stack, threat_type) {
      n          <- nrow(coords)
      categories <- replicate(4L, cbind(coords, value = 0), simplify = FALSE)

      for (i in seq_len(n)) {
        probs <- private$pixel_threat_probs(
          coords[i, "x"], coords[i, "y"], threat_stack, threat_type
        )
        if (!is.null(probs)) {
          for (j in seq_len(4L)) categories[[j]][i, "value"] <- probs[j]
        }
      }
      categories
    },

    # ── Vulnerability matrices ─────────────────────────────────────────────────

    #' @description Build per-pixel vulnerability matrices weighted by
    #'   intensity levels, or return scalar max vulnerability for PML.
    #'
    #' Vulnerability reference per pixel: \eqn{V_{ref} = sd(v) + max(v)}.
    #' Category i vulnerability: \eqn{V_i = \delta_i \cdot V_{ref}},
    #' where \eqn{\delta_i} are the intensity multipliers from \code{ActuarialConfig}.
    #'
    #' @param coords data.frame with columns \code{x}, \code{y}.
    #' @param vuln_stack \code{SpatRaster} of vulnerability layers.
    #' @param pml Logical. If TRUE returns scalar max(V_ref) for PML computation.
    #' @return List of 4 data.frames, or scalar numeric when \code{pml = TRUE}.
    vuln_matrices = function(coords, vuln_stack, pml = FALSE) {
      ref_vals <- vapply(
        seq_len(nrow(coords)),
        function(i) private$pixel_vuln_ref(coords[i, "x"], coords[i, "y"], vuln_stack),
        FUN.VALUE = numeric(1L)
      )

      if (pml) return(max(ref_vals))

      lapply(private$.config$intensity_levels, function(delta) {
        cbind(coords, value = ref_vals * delta)
      })
    },

    # ── Raster construction ────────────────────────────────────────────────────

    #' @description Convert a list of 4 data.frames to a 4-layer SpatRaster.
    #' @param matrices List of 4 data.frames with columns \code{x}, \code{y}, \code{value}.
    #' @return \code{SpatRaster} with 4 layers.
    matrices_to_raster = function(matrices) {
      if (length(matrices) != 4L) {
        stop("matrices_to_raster expects exactly 4 data.frames.")
      }
      layers <- lapply(matrices, function(df) {
        terra::rast(df[, c("x", "y", "value")], type = "xyz", crs = "EPSG:4326")
      })
      terra::rast(layers)
    },

    # ── TPR / PPR ──────────────────────────────────────────────────────────────

    #' @description Compute Tasa Pura de Riesgo per pixel.
    #'
    #' \deqn{TPR = \sum_{i=1}^{4} P(A_i) \cdot V(A_i)}
    #'
    #' @param threat_raster 4-layer \code{SpatRaster} of category probabilities.
    #' @param vuln_raster 4-layer \code{SpatRaster} of weighted vulnerability.
    #' @return Single-layer \code{SpatRaster}.
    pure_risk_rate = function(threat_raster, vuln_raster) {
      tpr_layers <- threat_raster * vuln_raster
      terra::app(tpr_layers, sum, na.rm = TRUE)
    },

    #' @description Compute Prima Pura de Riesgo: \eqn{PPR = TPR \times E}.
    #' @param tpr Single-layer \code{SpatRaster}.
    #' @param exposure \code{SpatRaster} monetary exposure surface.
    #' @return 2-layer \code{SpatRaster} with named layers PPR and TPR (3 d.p.).
    pure_risk_premium = function(tpr, exposure) {
      ppr    <- suppressWarnings(tpr * exposure)
      result <- c(round(ppr, 3L), round(tpr, 3L))
      names(result) <- c("PPR", "TPR")
      result
    },

    # ── Loss Exceedance Curve ──────────────────────────────────────────────────

    #' @description Max observed threat value for each layer in a stack.
    #'   Only positive, non-NA maxima are returned.
    #' @param stack \code{SpatRaster}.
    #' @return Numeric vector.
    layer_maxima = function(stack) {
      maxima <- vapply(seq_len(terra::nlyr(stack)), function(i) {
        terra::global(stack[[i]], "max", na.rm = TRUE)$max
      }, FUN.VALUE = numeric(1L))
      maxima[maxima > 0 & !is.na(maxima)]
    },

    #' @description Generate evaluation points for the exceedance curve.
    #'
    #' \deqn{A_e^k = \mu + k \cdot \sigma, \quad k \in \{0, 0.5, 1, 1.5, 2, 2.5, 3\}}
    #'
    #' @param amax Numeric vector of layer maxima.
    #' @return Numeric vector of 7 evaluation points.
    exceedance_points = function(amax) {
      mu    <- mean(amax)
      sigma <- sd(amax)
      mu + seq(0, 3, by = 0.5) * sigma
    },

    #' @description Probable Maximum Loss (monetary and percentage).
    #'
    #' \deqn{PML_{\$} = P(A > A_e) \cdot V_{max} \cdot E_{max}}
    #' \deqn{PML_{\%} = P(A > A_e) \cdot V_{max} \cdot 100}
    #'
    #' @param exceedance_prob Numeric. Exceedance probability of expected max threat.
    #' @param max_vuln Numeric. Maximum vulnerability reference value.
    #' @param exposure \code{SpatRaster} exposure layer.
    #' @return Named list: \code{monetary} (COP) and \code{percentage}.
    probable_maximum_loss = function(exceedance_prob, max_vuln, exposure) {
      max_exp <- terra::global(terra::setMinMax(exposure), "max")$max
      list(
        monetary   = round(exceedance_prob * max_vuln * max_exp, 2L),
        percentage = round(exceedance_prob * max_vuln * 100,     2L)
      )
    },

    #' @description Compute the full Loss Exceedance Curve for one municipality.
    #'
    #' Orchestrates:
    #' 1. Layer maxima extraction (\eqn{A_{max}}).
    #' 2. Best distribution selection over \eqn{A_{max}}.
    #' 3. Expected maximum threat (\eqn{A_e = \mu + \sigma}).
    #' 4. Exceedance points and probabilities.
    #' 5. PML monetary and percentage curves.
    #' 6. Return periods (\eqn{T = 1 / PE}).
    #'
    #' @param threat_stack Municipal \code{SpatRaster} threat stack.
    #' @param vuln_stack Municipal \code{SpatRaster} vulnerability stack.
    #' @param exposure Municipal \code{SpatRaster} exposure layer.
    #' @return Named list: PAe, PMLC, PMLT, RET.
    loss_exceedance_curve = function(threat_stack, vuln_stack, exposure) {
      amax      <- self$layer_maxima(threat_stack)
      best_dist <- private$.selector$select(amax)

      ae_expected <- mean(amax) + sd(amax)
      p_ae_max    <- best_dist$exceedance_probability(ae_expected)

      coords   <- private$.processor$pixel_coordinates(vuln_stack[[1L]])
      max_vuln <- self$vuln_matrices(coords, vuln_stack, pml = TRUE)
      pml_total <- self$probable_maximum_loss(p_ae_max, max_vuln, exposure)

      ae_points <- self$exceedance_points(amax)

      pae  <- vapply(ae_points, best_dist$exceedance_probability,  FUN.VALUE = numeric(1L))
      ret  <- 1 / pae
      pmlp <- vapply(ae_points, best_dist$cumulative_probability,  FUN.VALUE = numeric(1L)) * max_vuln

      max_exp <- terra::global(terra::setMinMax(exposure), "max")$max
      pmlc    <- pmlp * max_exp

      list(PAe = pae, PMLC = pmlc, PMLT = pml_total, RET = ret)
    },

    #' @description Serialise the CEP result to JSON and write to DBFS.
    #' @param curve_data Named list from \code{loss_exceedance_curve()}.
    #' @param municipal_code Character. DANE code for the municipality.
    #' @param params \code{ActuarialConfig} instance (for paths and date stamp).
    #' @param storage \code{StorageConnector} instance.
    save_curve_json = function(curve_data, municipal_code, params, storage) {
      file_name <- sprintf(
        "PML_CEP_%s_%s_%s.json",
        params$system_id, municipal_code, params$date_stamp()
      )

      payload <- c(
        list(name = "Curva Excedencia de Perdidas"),
        curve_data
      )

      write(rjson::toJSON(payload), file_name)

      dest_dir <- storage$resolve_path("sistema-productivo",
                                       params$export_paths()[["curve"]])
      dir.create(dest_dir, showWarnings = FALSE)
      storage$move_to_dbfs(
        file.path(getwd(), file_name),
        file.path(dest_dir, file_name)
      )
    }
  )
)
