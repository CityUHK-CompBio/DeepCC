# Constrain reticulate ephemeral resolution to Python <= 3.12 with
# Keras < 3.12 and TensorFlow < 2.20 (including via UV_CONSTRAINT so
# keras3::use_backend() retains the TensorFlow cap after resetting py_require).
.onLoad <- function(libname, pkgname) {
  constraints <- system.file("uv-constraints.txt", package = pkgname)
  if (nzchar(constraints)) {
    if (.Platform$OS.type == "windows") {
      constraints <- utils::shortPathName(constraints)
    }
    cur <- Sys.getenv("UV_CONSTRAINT", unset = "")
    parts <- if (nzchar(cur)) strsplit(cur, "[[:space:]]+")[[1]] else character()
    if (!(constraints %in% parts)) {
      Sys.setenv(UV_CONSTRAINT = paste(c(parts, constraints), collapse = " "))
    }
  }
  if (requireNamespace("reticulate", quietly = TRUE) &&
      exists("py_require", envir = asNamespace("reticulate"), inherits = FALSE)) {
    try(
      reticulate::py_require(
        c("keras>=3.8,<3.12", "h5py"),
        python_version = "<=3.12"
      ),
      silent = TRUE
    )
  }
}
