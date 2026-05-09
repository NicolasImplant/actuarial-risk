library(R6)
library(terra)
library(sf)
library(reticulate)

#' @title RasterProcessor
#'
#' @description
#' Manages all raster I/O and spatial operations using \pkg{terra} (successor
#' to the archived \pkg{raster}) and \pkg{sf} (successor to \pkg{rgdal}/\pkg{rgeos}).
#'
#' The reference resolution raster is lazily loaded on first use and cached
#' for the lifetime of the object — avoiding repeated DBFS reads during a run.
#'
#' Shapefile-based cropping delegates to a Python routine via \pkg{reticulate},
#' preserving the original workflow while keeping the R layer clean.
RasterProcessor <- R6::R6Class(
  classname = "RasterProcessor",

  private = list(
    .storage  = NULL,
    .ref_raster = NULL,   # lazy cache

    load_reference = function() {
      path <- private$.storage$resolve_path("transversal", "RefResolucion_10km")
      private$.ref_raster <- terra::rast(path)
    }
  ),

  public = list(
    #' @param storage A \code{StorageConnector} instance.
    initialize = function(storage) {
      private$.storage <- storage
    },

    #' @description Return the reference resolution raster, loading it once.
    reference_raster = function() {
      if (is.null(private$.ref_raster)) private$load_reference()
      private$.ref_raster
    },

    #' @description Crop and resample a raster to the 10 km reference grid.
    #' @param file_path Character. Absolute path to the input GeoTIFF.
    #' @return \code{SpatRaster} aligned to the reference grid with CRS EPSG:4326.
    align_to_reference = function(file_path) {
      ref  <- self$reference_raster()
      img  <- terra::rast(file_path)
      img  <- terra::crop(img, ref)
      img  <- terra::resample(img, ref, method = "bilinear")
      terra::crs(img) <- "EPSG:4326"
      img
    },

    #' @description Build a multi-layer stack from files matching a pattern.
    #'
    #' Files are filtered by \code{paste0(month, period)} in their names.
    #' Each file is aligned to the reference grid before stacking.
    #'
    #' @param directory Character. Root directory to search recursively.
    #' @param month Character. Zero-padded month string (e.g. "03").
    #' @param period Character. Decade/period code (e.g. "D1", "P1").
    #' @param min_layers Integer. Hard minimum — stops if fewer files found.
    #' @param warn_threshold Integer. Soft minimum — warns if below this count.
    #' @return \code{SpatRaster} stack.
    build_stack = function(directory, month, period,
                           min_layers = 10L, warn_threshold = 30L) {
      pattern <- paste0(month, period)
      files   <- list.files(directory, pattern = pattern,
                            recursive = TRUE, full.names = TRUE)
      n <- length(files)

      if (n < min_layers) {
        stop(sprintf(
          "Actuarial risk not computable: only %d surfaces found (minimum %d) in: %s",
          n, min_layers, directory
        ))
      }
      if (n < warn_threshold) {
        warning(sprintf(
          "Only %d surfaces found (recommended >= %d) in: %s",
          n, warn_threshold, directory
        ))
      }

      layers <- lapply(files, self$align_to_reference)
      terra::rast(layers)
    },

    #' @description Extract pixel centre coordinates from a raster.
    #' @param raster_obj \code{SpatRaster}. Uses the first layer.
    #' @return data.frame with columns \code{x} and \code{y}.
    pixel_coordinates = function(raster_obj) {
      terra::as.data.frame(raster_obj[[1L]], xy = TRUE, na.rm = FALSE)[, c("x", "y")]
    },

    #' @description Extract valid pixel values from a stack at (lon, lat).
    #'
    #' Returns only values that are non-NA, positive, and at most 1 — i.e.
    #' values interpretable as probabilities on the threat/vulnerability scale.
    #'
    #' @param stack \code{SpatRaster}.
    #' @param lon Numeric. Longitude.
    #' @param lat Numeric. Latitude.
    #' @return Numeric vector (may be length 0 if no valid values at location).
    extract_pixel = function(stack, lon, lat) {
      point <- terra::vect(matrix(c(lon, lat), ncol = 2L),
                           crs = "EPSG:4326")
      vals  <- as.numeric(terra::extract(stack, point)[, -1L])
      vals[!is.na(vals) & vals > 0 & vals <= 1]
    },

    #' @description Write a raster to GeoTIFF and move it to DBFS.
    #' @param raster_obj \code{SpatRaster}.
    #' @param file_name Character. Output filename (no path).
    #' @param dbfs_dir Character. Destination directory on DBFS.
    save_raster = function(raster_obj, file_name, dbfs_dir) {
      terra::writeRaster(raster_obj, file_name, filetype = "GTiff", overwrite = TRUE)
      private$.storage$move_to_dbfs(
        file.path(getwd(), file_name),
        file.path(dbfs_dir, file_name)
      )
    },

    #' @description Convert a raster to an ESRI Shapefile and move to DBFS.
    #' @param raster_obj \code{SpatRaster}.
    #' @param name Character. Layer/file base name.
    #' @param dbfs_dir Character. Destination directory on DBFS.
    save_as_shapefile = function(raster_obj, name, dbfs_dir) {
      polys    <- terra::as.polygons(raster_obj, na.rm = TRUE)
      sf_polys <- sf::st_as_sf(polys)

      dir.create(name, showWarnings = FALSE)
      sf::st_write(sf_polys, dsn = name, layer = name,
                   driver = "ESRI Shapefile", delete_layer = TRUE, quiet = TRUE)

      dest <- gsub("/dbfs", "dbfs:", file.path(dbfs_dir, name), fixed = TRUE)
      for (ext in c(".dbf", ".prj", ".shp", ".shx")) {
        private$.storage$move_to_dbfs(
          file.path(getwd(), name, paste0(name, ext)),
          file.path(dest, paste0(name, ext))
        )
      }
    },

    #' @description Crop a raster to a municipal shapefile using Python rioxarray.
    #'
    #' Writes a temporary GeoTIFF, invokes the Python clip routine (sourced
    #' from DBFS), reads the result back as a \code{SpatRaster}, and cleans up.
    #'
    #' @param raster_obj \code{SpatRaster}.
    #' @param shapefile_path Character. Absolute path to the municipal shapefile.
    #' @return \code{SpatRaster} clipped to the municipality boundary, or NULL on error.
    crop_to_municipality = function(raster_obj, shapefile_path) {
      temp_in  <- paste0("clip_in_",  private$.storage$random_token(), ".tif")
      temp_out <- paste0("clip_out_", private$.storage$random_token(), ".tif")

      tryCatch({
        terra::writeRaster(raster_obj, temp_in, filetype = "GTiff", overwrite = TRUE)

        reticulate::py_install(c("rasterio", "rioxarray", "geopandas"), pip = TRUE)
        reticulate::source_python(
          private$.storage$resolve_path("transversal", "Recorte_Python")
        )

        cropped <- cut_by_mask(shapefile_path,
                               paste0("file:", file.path(getwd(), temp_in)))
        cropped$rio$to_raster(temp_out, driver = "GTiff")

        terra::rast(temp_out)
      },
      error = function(e) {
        warning(sprintf("Crop to municipality failed: %s", e$message))
        NULL
      },
      finally = {
        private$.storage$delete_local(c(temp_in, temp_out))
      })
    }
  )
)
