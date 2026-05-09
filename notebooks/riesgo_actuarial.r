# Databricks notebook source

# MAGIC %md
# MAGIC # Riesgo Actuarial Agrícola
# MAGIC
# MAGIC **Versión:** 2.0.0 | **Plataforma:** Databricks Runtime 14.x LTS (R)
# MAGIC
# MAGIC ---
# MAGIC
# MAGIC ## Descripción
# MAGIC
# MAGIC Calcula la **Tasa Pura de Riesgo (TPR)**, la **Prima Pura de Riesgo (PPR)** y la
# MAGIC **Curva de Excedencia de Pérdidas (CEP)** por municipio, para los sistemas
# MAGIC productivos de arroz y maíz en las zonas priorizadas por la UPRA.
# MAGIC
# MAGIC ### Fórmulas centrales
# MAGIC
# MAGIC $$TPR = \sum_{i=1}^{4} P(A_i) \cdot V(A_i)$$
# MAGIC
# MAGIC $$PPR = TPR \times \text{Exposición}$$
# MAGIC
# MAGIC $$A_e^k = \mu_{A_{max}} + k \cdot \sigma_{A_{max}}, \quad k \in \{0,\, 0.5,\, \ldots,\, 3\}$$
# MAGIC
# MAGIC | Símbolo | Descripción |
# MAGIC |---------|-------------|
# MAGIC | $P(A_i)$ | Probabilidad de amenaza en categoría de severidad $i$, estimada por la distribución con menor estadístico KS |
# MAGIC | $V(A_i)$ | Vulnerabilidad ponderada por el multiplicador de intensidad $\delta_i$ |
# MAGIC | $A_e^k$ | Punto de evaluación $k$ en la curva de excedencia |
# MAGIC | $PE(A_e^k) = P(A > A_e^k)$ | Probabilidad de excedencia |
# MAGIC | $T_k = 1 / PE(A_e^k)$ | Período de retorno |

# COMMAND ----------

# MAGIC %md
# MAGIC ## Zonas en alcance
# MAGIC
# MAGIC ### Meta — Arroz (sistema 02)
# MAGIC
# MAGIC | Código DANE | Municipio |
# MAGIC |-------------|-----------|
# MAGIC | 50001 | Villavicencio |
# MAGIC | 50124 | Cabuyaro |
# MAGIC | 50287 | Fuente de Oro |
# MAGIC | 50573 | Puerto López |
# MAGIC
# MAGIC ### Tolima — Maíz (sistema 03)
# MAGIC
# MAGIC | Código DANE | Municipio |
# MAGIC |-------------|-----------|
# MAGIC | 73001 | Ibagué |
# MAGIC | 73055 | Armero-Guayabal |
# MAGIC | 73268 | Espinal |
# MAGIC | 73319 | Guamo |
# MAGIC | 73504 | Ortega |
# MAGIC | 73854 | Valle de San Juan |

# COMMAND ----------

# MAGIC %md
# MAGIC ## Flujo del algoritmo
# MAGIC
# MAGIC ```mermaid
# MAGIC flowchart TD
# MAGIC     A[Parámetros del Job\nthreat_type · system_id] --> B[ActuarialConfig\nvalidación y paths]
# MAGIC     B --> C[StorageConnector\nsecretos · DBFS · PostgreSQL]
# MAGIC     C --> D[RasterProcessor\nalineación resolución 10 km]
# MAGIC     D --> E[Stack amenaza\nStack vulnerabilidad\nExposición]
# MAGIC     E --> F[RiskCalculator]
# MAGIC     F --> G[threat_matrices\nP₁ P₂ P₃ P₄ por pixel]
# MAGIC     F --> H[vuln_matrices\nV₁ V₂ V₃ V₄ por pixel]
# MAGIC     G --> I["TPR = Σ Pᵢ·Vᵢ"]
# MAGIC     H --> I
# MAGIC     I --> J[PPR = TPR × Exposición]
# MAGIC     I --> K[DistributionSelector\nmejor ajuste KS]
# MAGIC     K --> L[Curva Excedencia\nPAe · PMLC · RET]
# MAGIC     J --> M[(DBFS\nTPR GeoTIFF\nPPR Shapefile)]
# MAGIC     L --> N[(DBFS\nCEP JSON por municipio)]
# MAGIC ```

# COMMAND ----------

# MAGIC %md
# MAGIC ## Parámetros de entrada
# MAGIC
# MAGIC | Parámetro | Tipo | Valores válidos | Descripción |
# MAGIC |-----------|------|-----------------|-------------|
# MAGIC | `threat_type` | String | `Def`, `Exc`, `Vie` | Déficit hídrico, exceso hídrico, vientos fuertes |
# MAGIC | `system_id` | String | `02`, `03` | Arroz (02), Maíz (03) |
# MAGIC
# MAGIC > **Nota:** Los parámetros se leen desde Databricks Job Widgets.
# MAGIC > Para ejecución interactiva, configure los widgets en la celda siguiente.

# COMMAND ----------

# MAGIC %md
# MAGIC ## Configuración del clúster
# MAGIC
# MAGIC Las siguientes librerías deben estar instaladas en el clúster, **no** en runtime.
# MAGIC Instálelas una vez desde **Cluster → Libraries → Install new**:
# MAGIC
# MAGIC | Paquete | Fuente | Propósito |
# MAGIC |---------|--------|-----------|
# MAGIC | `R6` | CRAN | OOP para las clases del modelo |
# MAGIC | `terra` | CRAN | Operaciones raster (reemplaza `raster`) |
# MAGIC | `sf` | CRAN | Operaciones vectoriales (reemplaza `rgdal`/`rgeos`) |
# MAGIC | `fitdistrplus` | CRAN | Ajuste de distribuciones estadísticas |
# MAGIC | `actuar` | CRAN | Distribución log-logística y funciones actuariales |
# MAGIC | `lubridate` | CRAN | Manejo de fechas |
# MAGIC | `RPostgres` | CRAN | Conexión PostgreSQL |
# MAGIC | `DBI` | CRAN | Interfaz de base de datos |
# MAGIC | `reticulate` | CRAN | Interoperabilidad R-Python |
# MAGIC | `rjson` | CRAN | Serialización JSON |

# COMMAND ----------

# MAGIC %md
# MAGIC ## Instalación de dependencias del sistema
# MAGIC
# MAGIC Ejecutar solo si GDAL no está presente en el clúster.

# COMMAND ----------

# MAGIC %sh
# MAGIC apt-get update -qq
# MAGIC apt-get install -y --no-install-recommends libgdal-dev gdal-bin

# COMMAND ----------

# MAGIC %md
# MAGIC ## Dependencias Python para recorte raster

# COMMAND ----------

# MAGIC %pip install rasterio rioxarray geopandas xarray

# COMMAND ----------

# MAGIC %md
# MAGIC ## Widgets de parámetros
# MAGIC
# MAGIC Descomentar para ejecución interactiva. En modo Job, los valores
# MAGIC provienen del job trigger y no requieren redefinición.

# COMMAND ----------

# dbutils.widgets.text("threat_type", "Def")
# dbutils.widgets.text("system_id",   "02")

# COMMAND ----------

# MAGIC %md
# MAGIC ## Carga de módulos

# COMMAND ----------

# Los módulos se almacenan en DBFS y se cargan via source().
# En desarrollo local o CI, pueden resolverse desde el sistema de archivos.

MODULE_BASE <- "/dbfs/mnt/transversal/actuarial-risk/R"

source(file.path(MODULE_BASE, "config.R"))
source(file.path(MODULE_BASE, "storage.R"))
source(file.path(MODULE_BASE, "raster_processor.R"))
source(file.path(MODULE_BASE, "distribution.R"))
source(file.path(MODULE_BASE, "risk_calculator.R"))

# COMMAND ----------

# MAGIC %md
# MAGIC ## Inicialización

# COMMAND ----------

TASK_ID <- 602L

storage   <- StorageConnector$new()
storage$source_from_storage("transversal", "Logs_R")

threat_type <- storage$get_job_parameter("threat_type")
system_id   <- storage$get_job_parameter("system_id")

config    <- ActuarialConfig$new(threat_type = threat_type, system_id = system_id)
processor <- RasterProcessor$new(storage = storage)
calculator <- RiskCalculator$new(config = config, processor = processor)

message(sprintf(
  "Run initialised — system: %s | threat: %s | date: %s",
  config$system_id, config$threat_type, config$date_stamp()
))

# COMMAND ----------

# MAGIC %md
# MAGIC ## Carga de datos

# COMMAND ----------

load_inputs <- function(config, storage, processor) {
  paths      <- config$import_paths()
  date_stamp <- config$date_stamp()
  month      <- substr(date_stamp, 5L, 6L)

  threat_dir <- storage$resolve_path("sistema-productivo", paths$threat)
  vuln_dir   <- storage$resolve_path("sistema-productivo", paths$vuln)
  exp_path   <- storage$resolve_path("sistema-productivo", config$exposure_path())

  exp_file <- list.files(exp_path,
                         pattern    = paste0(date_stamp, ".tif"),
                         recursive  = TRUE,
                         full.names = TRUE)
  if (length(exp_file) == 0L) stop("Exposure raster not found for date: ", date_stamp)

  list(
    threat   = processor$build_stack(threat_dir, month, "D1"),
    vuln     = processor$build_stack(vuln_dir,   month, "P1"),
    exposure = terra::rast(exp_file[[1L]])
  )
}

# COMMAND ----------

# MAGIC %md
# MAGIC ## Cómputo TPR y PPR

# COMMAND ----------

compute_tpr_ppr <- function(inputs, config, processor, calculator, storage) {
  zone      <- config$zone_refs()
  base_path <- storage$resolve_path("transversal", zone$base_raster)
  coords    <- processor$pixel_coordinates(terra::rast(base_path))
  date_stamp <- config$date_stamp()

  threat_mats <- calculator$threat_matrices(coords, inputs$threat, config$threat_type)
  vuln_mats   <- calculator$vuln_matrices(coords, inputs$vuln)

  threat_raster <- calculator$matrices_to_raster(threat_mats)
  vuln_raster   <- calculator$matrices_to_raster(vuln_mats)

  tpr <- calculator$pure_risk_rate(threat_raster, vuln_raster)
  ppr <- calculator$pure_risk_premium(tpr, inputs$exposure)

  export  <- config$export_paths()
  tpr_dir <- paste0(storage$resolve_path("sistema-productivo", export$tpr),
                    "/", substr(date_stamp, 1L, 4L), "/")
  ppr_dir <- paste0(storage$resolve_path("sistema-productivo", export$ppr),
                    "/", substr(date_stamp, 1L, 4L), "/")

  tpr_name <- sprintf("TPR_%s_%s01.tif",   config$system_id, date_stamp)
  ppr_name <- sprintf("PPR_%s_%s01",       config$system_id, date_stamp)

  processor$save_raster(tpr, tpr_name, tpr_dir)
  processor$save_as_shapefile(ppr, ppr_name, ppr_dir)

  tpr
}

# COMMAND ----------

# MAGIC %md
# MAGIC ## Curvas de excedencia de pérdidas por municipio

# COMMAND ----------

compute_loss_curves <- function(tpr_global, inputs, config, processor, calculator, storage) {
  for (code in config$municipal_codes()) {
    shapefile_key  <- config$municipal_shapefile(code)
    shapefile_path <- storage$resolve_path("transversal", shapefile_key)

    token <- storage$random_token()
    clipped <- list(
      threat   = processor$crop_to_municipality(inputs$threat,   shapefile_path),
      vuln     = processor$crop_to_municipality(inputs$vuln,     shapefile_path),
      exposure = processor$crop_to_municipality(inputs$exposure, shapefile_path)
    )

    if (any(vapply(clipped, is.null, FUN.VALUE = logical(1L)))) {
      warning(sprintf("Skipping municipality %s — crop returned NULL", code))
      next
    }

    curve <- calculator$loss_exceedance_curve(
      threat_stack = clipped$threat,
      vuln_stack   = clipped$vuln,
      exposure     = clipped$exposure
    )

    calculator$save_curve_json(curve, code, config, storage)
    message(sprintf("CEP computed and saved for municipality: %s", code))
  }
}

# COMMAND ----------

# MAGIC %md
# MAGIC ## Main

# COMMAND ----------

main <- function() {
  tryCatch({
    task_process_state(TASK_ID, "Running")

    inputs <- load_inputs(config, storage, processor)
    tpr    <- compute_tpr_ppr(inputs, config, processor, calculator, storage)
    compute_loss_curves(tpr, inputs, config, processor, calculator, storage)

    update_task_process(TASK_ID, "Successfully completed")
    message("Actuarial risk run completed successfully.")
  },
  error = function(e) {
    task_process_error(TASK_ID, conditionMessage(e), "", "")
    update_task_process(TASK_ID, paste("Error:", e$message))
    stop(e)
  })
}

# COMMAND ----------

main()
