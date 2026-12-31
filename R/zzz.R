# Constrain reticulate ephemeral resolution away from Keras >= 3.12 where
# TensorFlow tf_export attempts to set `_tf_api_names` on C builtin methods.
.onLoad <- function(libname, pkgname) {
  if (requireNamespace("reticulate", quietly = TRUE) &&
      exists("py_require", envir = asNamespace("reticulate"), inherits = FALSE)) {
    try(reticulate::py_require(c("keras>=3.8,<3.12", "tensorflow<2.20", "h5py")), silent = TRUE)
  }
}
