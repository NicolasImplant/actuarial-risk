library(R6)
library(DBI)
library(RPostgres)

#' @title StorageConnector
#'
#' @description
#' Abstracts all I/O operations that depend on the Databricks environment:
#' secret management, PostgreSQL connections, DBFS file moves, and widget
#' parameter reading. Isolating these here makes the rest of the codebase
#' testable without a live cluster.
#'
#' Connection lifecycle: each public method that needs the database opens
#' a connection, executes, and closes it via \code{on.exit()}, so callers
#' never need to manage connection state manually.
StorageConnector <- R6::R6Class(
  classname = "StorageConnector",

  private = list(
    # Databricks secret scope name
    SECRET_SCOPE = "SecretScopeSigra",

    open_connection = function() {
      DBI::dbConnect(
        RPostgres::Postgres(),
        dbname   = dbutils.secrets.get(scope = private$SECRET_SCOPE, key = "dbName"),
        host     = dbutils.secrets.get(scope = private$SECRET_SCOPE, key = "dbHost"),
        port     = as.integer(dbutils.secrets.get(scope = private$SECRET_SCOPE, key = "dbPort")),
        user     = dbutils.secrets.get(scope = private$SECRET_SCOPE, key = "dbUser-vul"),
        password = dbutils.secrets.get(scope = private$SECRET_SCOPE, key = "dbPass-vul")
      )
    },

    # Parameterised query — avoids string-interpolation injection risk
    path_query = function(context, var_name) {
      "SELECT contenedor || path FROM \"Transversal\".\"Tabla_Referencia\"
       WHERE contenedor = $1 AND var_name = $2"
    }
  ),

  public = list(
    #' @description Resolve a logical storage key to an absolute DBFS path.
    #' @param context Character. Storage context identifier (e.g. "transversal").
    #' @param var_name Character. Variable name key in Tabla_Referencia.
    #' @return Character. Absolute path prefixed with \code{/dbfs/mnt/}.
    resolve_path = function(context, var_name) {
      conn <- private$open_connection()
      on.exit(DBI::dbDisconnect(conn), add = TRUE)

      result <- DBI::dbGetQuery(
        conn,
        private$path_query(context, var_name),
        params = list(context, var_name)
      )

      if (nrow(result) == 0L) {
        stop(sprintf("No path registered for context='%s', var_name='%s'", context, var_name))
      }

      paste0("/dbfs/mnt/", result[[1L]])
    },

    #' @description Read a Databricks job widget parameter.
    #' @param param Character. Widget name.
    #' @return Character value, or NULL with a warning if unavailable.
    get_job_parameter = function(param) {
      tryCatch(
        {
          value <- dbutils.widgets.get(param)
          message(sprintf("Parameter '%s' loaded: %s", param, value))
          value
        },
        error = function(e) {
          warning(sprintf("Widget '%s' not available: %s", param, e$message))
          NULL
        }
      )
    },

    #' @description Move a local file to a DBFS path.
    #' @param local_path Character. Absolute local path (without \code{file://}).
    #' @param dbfs_path Character. Destination DBFS path (with \code{/dbfs/mnt/} prefix).
    move_to_dbfs = function(local_path, dbfs_path) {
      dbutils.fs.mv(
        paste0("file://", local_path),
        gsub("/dbfs", "dbfs:", dbfs_path, fixed = TRUE)
      )
    },

    #' @description Delete local files, warning for any that do not exist.
    #' @param paths Character vector. Absolute local paths to remove.
    delete_local = function(paths) {
      for (path in paths) {
        if (file.exists(path)) {
          file.remove(path)
        } else {
          warning(sprintf("File not found for deletion: %s", path))
        }
      }
    },

    #' @description Generate a short random alphanumeric token for unique filenames.
    #' @param length Integer. Token length (default 5).
    #' @return Character string of random alphanumeric characters.
    random_token = function(length = 5L) {
      chars <- c(letters, LETTERS, as.character(0:9))
      paste0(sample(chars, length, replace = TRUE), collapse = "")
    },

    #' @description Source an R script stored in DBFS.
    #' @param context Character. Storage context.
    #' @param var_name Character. Key for the script path in Tabla_Referencia.
    source_from_storage = function(context, var_name) {
      path <- self$resolve_path(context, var_name)
      source(path)
    }
  )
)
