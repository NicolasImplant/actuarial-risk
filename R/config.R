library(R6)
library(lubridate)

#' @title ActuarialConfig
#'
#' @description
#' Centralises all configuration for a single actuarial risk run.
#' Validates job parameters on construction and exposes typed accessors
#' for path keys, constants, and date stamps.
#'
#' Probability thresholds define four severity categories:
#'   \itemize{
#'     \item Normal:   P in [0,      lim_inf)
#'     \item Moderate: P in [lim_inf, lim_int)
#'     \item Strong:   P in [lim_int, lim_sup)
#'     \item Extreme:  P in [lim_sup, 1]
#'   }
#'
#' Intensity levels are agronomic loss multipliers calibrated per
#' productive system (rice / maize), applied to the vulnerability
#' surface at each severity category.
ActuarialConfig <- R6::R6Class(
  classname = "ActuarialConfig",

  private = list(
    .threat_type = NULL,
    .system_id   = NULL,

    VALID_THREAT_TYPES = c("Def", "Exc", "Vie"),
    VALID_SYSTEM_IDS   = c("02", "03"),

    # ── Input path registry ────────────────────────────────────────────────────
    # Keys are resolved at runtime via StorageConnector$resolve_path().
    # Credentials and bucket names intentionally absent from source control.
    IMPORT_PATHS = list(
      "02" = list(
        "Def" = list(threat = "Amenaza_Deficit_Hidrico_Arroz_Root_Path",
                     vuln   = "Vulnerabilidad_Deficit_Hidrico_Arroz_Root_Path"),
        "Exc" = list(threat = "Amenaza_Exceso_Hidrico_Arroz_Root_Path",
                     vuln   = "Vulnerabilidad_Exceso_Hidrico_Arroz_Root_Path"),
        "Vie" = list(threat = "Amenaza_Vientos_Fuertes_Arroz_Root_Path",
                     vuln   = "Vulnerabilidad_Vientos_Fuertes_Arroz_Root_Path"),
        "Exp" = list(exposure = "Exposicion_Arroz_Root_Path")
      ),
      "03" = list(
        "Def" = list(threat = "Amenaza_Deficit_Hidrico_Maiz_Root_Path",
                     vuln   = "Vulnerabilidad_Deficit_Hidrico_Maiz_Root_Path"),
        "Exc" = list(threat = "Amenaza_Exceso_Hidrico_Maiz_Root_Path",
                     vuln   = "Vulnerabilidad_Exceso_Hidrico_Maiz_Root_Path"),
        "Vie" = list(threat = "Amenaza_Vientos_Fuertes_Maiz_Root_Path",
                     vuln   = "Vulnerabilidad_Vientos_Fuertes_Maiz_Root_Path"),
        "Exp" = list(exposure = "Exposicion_Maiz_Root_Path")
      )
    ),

    # ── Output path registry ───────────────────────────────────────────────────
    EXPORT_PATHS = list(
      "02" = list(
        "Def" = list(tpr = "Superficies_TPR_Deficit_Arroz",
                     ppr = "Superficies_PPR_Deficit_Arroz",
                     curve = "Curva_Excedencia_Perdidas_Deficit_Arroz"),
        "Exc" = list(tpr = "Superficies_TPR_Exceso_Arroz",
                     ppr = "Superficies_PPR_Exceso_Arroz",
                     curve = "Curva_Excedencia_Perdidas_Exceso_Arroz"),
        "Vie" = list(tpr = "Superficies_TPR_Vientos_Arroz",
                     ppr = "Superficies_PPR_Vientos_Arroz",
                     curve = "Curva_Excedencia_Perdidas_Vientos_Arroz")
      ),
      "03" = list(
        "Def" = list(tpr = "Superficies_TPR_Deficit_Maiz",
                     ppr = "Superficies_PPR_Deficit_Maiz",
                     curve = "Curva_Excedencia_Perdidas_Deficit_Maiz"),
        "Exc" = list(tpr = "Superficies_TPR_Exceso_Maiz",
                     ppr = "Superficies_PPR_Exceso_Maiz",
                     curve = "Curva_Excedencia_Perdidas_Exceso_Maiz"),
        "Vie" = list(tpr = "Superficies_TPR_Vientos_Maiz",
                     ppr = "Superficies_PPR_Vientos_Maiz",
                     curve = "Curva_Excedencia_Perdidas_Vientos_Maiz")
      )
    ),

    # ── Spatial zone references ────────────────────────────────────────────────
    ZONE_REFS = list(
      "02" = list(shapefile    = "Riesgo_Actuarial_Shape_02",
                  base_raster  = "Riesgo_Actuarial_Base_02"),
      "03" = list(shapefile    = "Riesgo_Actuarial_Shape_03",
                  base_raster  = "Riesgo_Actuarial_Base_03")
    ),

    # ── Municipal DANE codes → shapefile keys ──────────────────────────────────
    # Meta: rice (02) — UPRA priority zones
    # Tolima: maize (03) — UPRA priority zones
    MUNICIPAL_SHAPEFILES = list(
      "02" = list(
        "50287" = "Riesgo_Actuarial_Fuente_de_oro",
        "50001" = "Riesgo_Actuarial_Villavicencio",
        "50124" = "Riesgo_Actuarial_Cabuyaro",
        "50573" = "Riesgo_Actuarial_Puerto_Lopez"
      ),
      "03" = list(
        "73001" = "Riesgo_Actuarial_Ibague",
        "73055" = "Riesgo_Actuarial_Armero",
        "73268" = "Riesgo_Actuarial_Espinal",
        "73319" = "Riesgo_Actuarial_Guamo",
        "73504" = "Riesgo_Actuarial_Ortega",
        "73854" = "Riesgo_Actuarial_Valle_de_San_Juan"
      )
    ),

    validate = function() {
      if (!private$.threat_type %in% private$VALID_THREAT_TYPES) {
        stop(sprintf(
          "Invalid threat_type: '%s'. Must be one of: %s",
          private$.threat_type,
          paste(private$VALID_THREAT_TYPES, collapse = ", ")
        ))
      }
      if (!private$.system_id %in% private$VALID_SYSTEM_IDS) {
        stop(sprintf(
          "Invalid system_id: '%s'. Must be one of: %s",
          private$.system_id,
          paste(private$VALID_SYSTEM_IDS, collapse = ", ")
        ))
      }
    }
  ),

  active = list(
    #' @field threat_type Character. Read-only threat type for this run.
    threat_type = function() private$.threat_type,

    #' @field system_id Character. Read-only productive system ID for this run.
    system_id = function() private$.system_id
  ),

  public = list(
    #' Probability thresholds for severity categories (see class description).
    probability_limits = c(lim_inf = 0.25, lim_int = 0.75, lim_sup = 1.0),

    #' Intensity multipliers: fraction of vulnerability realised per category.
    #' Values calibrated from agronomic loss functions for the productive systems.
    intensity_levels = c(0.05, 0.15, 0.31, 0.42),

    #' Internal task tracking identifier.
    task_id = 602L,

    #' @description Create a config for one actuarial risk run.
    #' @param threat_type Character. "Def" (deficit), "Exc" (excess), or "Vie" (wind).
    #' @param system_id Character. "02" (rice) or "03" (maize).
    initialize = function(threat_type, system_id) {
      private$.threat_type <- threat_type
      private$.system_id   <- system_id
      private$validate()
    },

    #' @description Path keys for threat and vulnerability inputs.
    #' @return Named list with elements \code{threat} and \code{vuln}.
    import_paths = function() {
      private$IMPORT_PATHS[[private$.system_id]][[private$.threat_type]]
    },

    #' @description Path key for the exposure raster.
    exposure_path = function() {
      private$IMPORT_PATHS[[private$.system_id]][["Exp"]][["exposure"]]
    },

    #' @description Path keys for TPR, PPR, and CEP outputs.
    #' @return Named list with elements \code{tpr}, \code{ppr}, and \code{curve}.
    export_paths = function() {
      private$EXPORT_PATHS[[private$.system_id]][[private$.threat_type]]
    },

    #' @description Keys for the system's spatial reference files.
    #' @return Named list with elements \code{shapefile} and \code{base_raster}.
    zone_refs = function() {
      private$ZONE_REFS[[private$.system_id]]
    },

    #' @description DANE codes for all municipalities in scope for this system.
    municipal_codes = function() {
      names(private$MUNICIPAL_SHAPEFILES[[private$.system_id]])
    },

    #' @description Shapefile path key for one municipality.
    #' @param code Character. DANE municipal code.
    municipal_shapefile = function(code) {
      registry <- private$MUNICIPAL_SHAPEFILES[[private$.system_id]]
      if (!code %in% names(registry)) {
        stop(sprintf(
          "Municipal code '%s' not registered for system '%s'",
          code, private$.system_id
        ))
      }
      registry[[code]]
    },

    #' @description Date stamp string for output filenames: "YYYYMM".
    date_stamp = function() {
      paste0(
        lubridate::year(Sys.Date()),
        sprintf("%02d", lubridate::month(Sys.Date()))
      )
    }
  )
)
