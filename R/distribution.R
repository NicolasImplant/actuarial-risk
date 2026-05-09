library(R6)
library(fitdistrplus)
library(actuar)

# ══════════════════════════════════════════════════════════════════════════════
# Abstract base
# ══════════════════════════════════════════════════════════════════════════════

#' @title DistributionFitter
#'
#' @description
#' Abstract base class for parametric distribution fitting on pixel loss data.
#'
#' Concrete subclasses implement \code{fit()} and \code{cdf()}. All actuarial
#' probability computations — category probabilities, exceedance, cumulative —
#' are derived from those two methods and live here in the base class, so
#' subclasses remain minimal and consistent.
#'
#' Fitting uses the Maximum Goodness-of-Fit Estimator (MGE) with the
#' Kolmogorov-Smirnov (KS) distance, appropriate for bounded loss data
#' in [0, 1].
#'
#' @section Severity categories:
#' The four categories are defined by probability thresholds:
#' \itemize{
#'   \item Category 1 (Normal):   \eqn{P \in [0,      \ell_1)}
#'   \item Category 2 (Moderate): \eqn{P \in [\ell_1,  \ell_2)}
#'   \item Category 3 (Strong):   \eqn{P \in [\ell_2,  \ell_3)}
#'   \item Category 4 (Extreme):  \eqn{P \in [\ell_3,  1]}
#' }
DistributionFitter <- R6::R6Class(
  classname = "DistributionFitter",

  private = list(
    .fit_result = NULL
  ),

  active = list(
    #' @field fit_result The fitdistrplus object, or NULL before fitting.
    fit_result = function() private$.fit_result,

    #' @field ks_statistic Kolmogorov-Smirnov goodness-of-fit statistic.
    ks_statistic = function() {
      if (is.null(private$.fit_result)) {
        stop("Distribution not yet fitted. Call $fit(data) first.")
      }
      fitdistrplus::gofstat(list(private$.fit_result))$ks
    }
  ),

  public = list(
    #' @description Fit distribution parameters to pixel data.
    #' @param data Numeric vector of pixel values in (0, 1].
    #' @return self invisibly, enabling method chaining: \code{Dist$new()$fit(x)$cdf(0.5)}.
    fit = function(data) {
      stop("Abstract — implement fit() in a concrete subclass.")
    },

    #' @description Cumulative distribution function evaluated at q.
    #' @param q Numeric. Quantile.
    #' @return Numeric in [0, 1].
    cdf = function(q) {
      stop("Abstract — implement cdf() in a concrete subclass.")
    },

    #' @description Probability mass in each of the four severity categories.
    #'
    #' Uses the CDF difference method:
    #' \deqn{P_1 = F(\ell_1)}
    #' \deqn{P_2 = F(\ell_2) - F(\ell_1)}
    #' \deqn{P_3 = F(\ell_3) - F(\ell_2)}
    #' \deqn{P_4 = 1 - F(\ell_3)}
    #'
    #' @param limits Named numeric vector with elements \code{lim_inf},
    #'   \code{lim_int}, and \code{lim_sup}.
    #' @return Numeric vector of length 4 summing to approximately 1.
    category_probabilities = function(limits) {
      c(
        self$cdf(limits["lim_inf"]),
        self$cdf(limits["lim_int"]) - self$cdf(limits["lim_inf"]),
        self$cdf(limits["lim_sup"]) - self$cdf(limits["lim_int"]),
        1 - self$cdf(limits["lim_sup"])
      )
    },

    #' @description Exceedance probability: \eqn{P(X > t) = 1 - F(t)}.
    #' @param threshold Numeric.
    exceedance_probability = function(threshold) {
      1 - self$cdf(threshold)
    },

    #' @description Cumulative probability: \eqn{P(X \leq t) = F(t)}.
    #' @param threshold Numeric.
    cumulative_probability = function(threshold) {
      self$cdf(threshold)
    }
  )
)

# ══════════════════════════════════════════════════════════════════════════════
# Concrete distributions
# ══════════════════════════════════════════════════════════════════════════════

#' @title ExponentialDist
#' @description Exponential distribution. Single-parameter family; appropriate
#'   for data with a monotone decreasing density.
ExponentialDist <- R6::R6Class(
  classname = "ExponentialDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "exp", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      pexp(q, rate = private$.fit_result$estimate[["rate"]])
    }
  )
)

#' @title WeibullDist
#' @description Weibull distribution. Flexible two-parameter family; widely
#'   used in reliability and extreme-event modelling.
WeibullDist <- R6::R6Class(
  classname = "WeibullDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "weibull", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      pweibull(q,
               shape = private$.fit_result$estimate[["shape"]],
               scale = private$.fit_result$estimate[["scale"]])
    }
  )
)

#' @title LogNormalDist
#' @description Log-normal distribution. Common for multiplicative phenomena
#'   such as precipitation accumulation and crop loss ratios.
LogNormalDist <- R6::R6Class(
  classname = "LogNormalDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "lnorm", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      plnorm(q,
             meanlog = private$.fit_result$estimate[["meanlog"]],
             sdlog   = private$.fit_result$estimate[["sdlog"]])
    }
  )
)

#' @title NormalDist
#' @description Gaussian distribution. Included for completeness; rarely the
#'   best fit for bounded loss data but valid for large, symmetric samples.
NormalDist <- R6::R6Class(
  classname = "NormalDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "norm", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      pnorm(q,
            mean = private$.fit_result$estimate[["mean"]],
            sd   = private$.fit_result$estimate[["sd"]])
    }
  )
)

#' @title GammaDist
#' @description Gamma distribution. Two-parameter family; natural for
#'   non-negative, right-skewed data such as threat intensity indices.
GammaDist <- R6::R6Class(
  classname = "GammaDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "gamma", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      pgamma(q,
             shape = private$.fit_result$estimate[["shape"]],
             rate  = private$.fit_result$estimate[["rate"]])
    }
  )
)

#' @title BetaDist
#' @description Beta distribution. Bounded on (0, 1); the natural choice for
#'   probability-valued threat and vulnerability indices.
BetaDist <- R6::R6Class(
  classname = "BetaDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "beta", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      pbeta(q,
            shape1 = private$.fit_result$estimate[["shape1"]],
            shape2 = private$.fit_result$estimate[["shape2"]])
    }
  )
)

#' @title UniformDist
#' @description Uniform distribution. Serves as the null hypothesis in the
#'   KS selection — data with no discernible concentration pattern.
UniformDist <- R6::R6Class(
  classname = "UniformDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "unif", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      punif(q,
            min = private$.fit_result$estimate[["min"]],
            max = private$.fit_result$estimate[["max"]])
    }
  )
)

#' @title LogisticDist
#' @description Logistic distribution. Symmetric, heavier-tailed than normal;
#'   useful when data are concentrated around a central value.
LogisticDist <- R6::R6Class(
  classname = "LogisticDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "logis", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      plogis(q,
             location = private$.fit_result$estimate[["location"]],
             scale    = private$.fit_result$estimate[["scale"]])
    }
  )
)

#' @title LogLogisticDist
#' @description Log-logistic distribution (from \pkg{actuar}). Heavy right
#'   tail; useful for extreme-event-dominated wind threat data.
LogLogisticDist <- R6::R6Class(
  classname = "LogLogisticDist",
  inherit = DistributionFitter,
  public = list(
    fit = function(data) {
      private$.fit_result <- fitdistrplus::fitdist(data, "llogis", method = "mge", gof = "KS")
      invisible(self)
    },
    cdf = function(q) {
      actuar::pllogis(q,
                      shape = private$.fit_result$estimate[["shape"]],
                      scale = private$.fit_result$estimate[["scale"]])
    }
  )
)

# ══════════════════════════════════════════════════════════════════════════════
# Special case: Student-t for wind threat
# ══════════════════════════════════════════════════════════════════════════════

#' @title StudentDist
#'
#' @description
#' Student-t distribution for wind-threat pixel series.
#'
#' Wind speed series within a pixel are modelled as realisations of a
#' non-central t-distribution. Parameters are estimated empirically:
#' \itemize{
#'   \item Non-centrality parameter (ncp): sample mean of the pixel series.
#'   \item Degrees of freedom: n - 1.
#' }
#' This class does not use \pkg{fitdistrplus}; \code{ks_statistic} is
#' therefore unavailable and \code{DistributionSelector} handles it as a
#' special case rather than a KS candidate.
StudentDist <- R6::R6Class(
  classname = "StudentDist",
  inherit = DistributionFitter,

  private = list(
    .ncp = NULL,
    .df  = NULL
  ),

  active = list(
    ks_statistic = function() {
      stop("KS statistic is not available for StudentDist (empirical parameter estimation).")
    }
  ),

  public = list(
    fit = function(data) {
      private$.ncp <- mean(data)
      private$.df  <- length(data) - 1L
      invisible(self)
    },
    cdf = function(q) {
      pt(q, df = private$.df, ncp = private$.ncp, lower.tail = TRUE)
    }
  )
)

# ══════════════════════════════════════════════════════════════════════════════
# Distribution selector
# ══════════════════════════════════════════════════════════════════════════════

#' @title DistributionSelector
#'
#' @description
#' Fits all registered candidate distributions to pixel data and selects
#' the one with the smallest Kolmogorov-Smirnov statistic. Returns the
#' winning \code{DistributionFitter} instance, ready for probability queries.
#'
#' Failures during individual fits (e.g. convergence errors for bounded
#' distributions on unbounded data) are caught silently and that candidate
#' is excluded from competition.
DistributionSelector <- R6::R6Class(
  classname = "DistributionSelector",

  private = list(
    .limits = NULL,

    # Named list: name -> R6 class generator.
    # Order is irrelevant — selection is by KS, not position.
    CANDIDATES = list(
      exponential  = ExponentialDist,
      weibull      = WeibullDist,
      log_normal   = LogNormalDist,
      normal       = NormalDist,
      gamma        = GammaDist,
      beta         = BetaDist,
      uniform      = UniformDist,
      logistic     = LogisticDist,
      log_logistic = LogLogisticDist
    ),

    fit_all = function(data) {
      fitted <- lapply(private$CANDIDATES, function(cls) {
        tryCatch(
          cls$new()$fit(data),
          error   = function(e) NULL,
          warning = function(w) NULL
        )
      })
      Filter(Negate(is.null), fitted)
    },

    select_by_ks = function(fitted_list) {
      fit_objects <- lapply(fitted_list, function(d) d$fit_result)
      metrics     <- fitdistrplus::gofstat(fit_objects, fitnames = names(fit_objects))
      best_name   <- names(which.min(metrics$ks))
      fitted_list[[best_name]]
    }
  ),

  public = list(
    #' @param limits Named numeric vector (lim_inf, lim_int, lim_sup) from
    #'   \code{ActuarialConfig$probability_limits}.
    initialize = function(limits) {
      private$.limits <- limits
    },

    #' @description Select the best-fitting distribution for pixel data.
    #' @param data Numeric vector of pixel values.
    #' @return A fitted \code{DistributionFitter} instance.
    select = function(data) {
      fitted <- private$fit_all(data)
      if (length(fitted) == 0L) {
        stop("No candidate distribution could be fitted to the provided data.")
      }
      private$select_by_ks(fitted)
    },

    #' @description Compute four-category probabilities using the best fit.
    #' @param data Numeric vector of pixel values.
    #' @return Numeric vector of length 4.
    category_probabilities = function(data) {
      self$select(data)$category_probabilities(private$.limits)
    }
  )
)
