.deepcc_state <- new.env(parent = emptyenv())
.deepcc_state$session_gen <- 1L

#' Validate that a DeepCC model handle matches the active Keras session generation
#' @noRd
checkDeepCCSession <- function(DeepCCModel) {
  gen <- DeepCCModel$session_gen
  if (!is.null(gen) && !identical(as.integer(gen), as.integer(.deepcc_state$session_gen))) {
    stop(sprintf(
      "DeepCC model handle was created in Keras session generation %d, but active session generation is %d after clear_session = TRUE; reload or retrain the model.",
      as.integer(gen), as.integer(.deepcc_state$session_gen)
    ), call. = FALSE)
  }
  invisible(TRUE)
}

#' Train DeepCC Model
#'
#' This function trains DeepCC Model on the training data using the modern
#' \code{keras3} interface. The network architecture, training recipe, and
#' legacy model format are preserved from DeepCC 0.1.1.
#'
#' @param trainData a data.frame containing functional spectra of training data (each row presents one sample)
#' @param trainLabels a character vector containing lables of training data
#' @param epochs the number of epochs
#' @param dropout dropout rate
#' @param activation_func activation funtion
#' @param validation_split fraction of training data to use for validation
#' @param clear_session logical; if \code{TRUE}, call \code{keras3::clear_session()}
#'   before building the network and increment the internal session generation
#'   (invalidating previously loaded/trained model handles in this R process).
#'   Defaults to \code{FALSE} so concurrent model handles remain valid.
#' @return a trained DeepCC model with \code{classifier}, \code{levels},
#'   \code{feature_names}, and \code{session_gen} fields
#' @export
#' @examples
#' \dontrun{
#' set.seed(42)
#' eps <- as.data.frame(matrix(rnorm(20*50), nrow=20, ncol=50))
#' colnames(eps) <- paste0("F", seq_len(50))
#' labels <- sample(c("A", "B", "C"), 20, replace=TRUE)
#' deepcc_model <- train_DeepCC_model(eps, labels, epochs=2)
#' }
train_DeepCC_model <- function(trainData, trainLabels, epochs = 100, dropout = 0.4, activation_func = "selu", validation_split = 0.2, clear_session = FALSE){
  trainData <- as.matrix(trainData)
  feature_names <- colnames(trainData)

  ind <- !is.na(trainLabels)
  x_train <- trainData[ind, , drop = FALSE]
  y_train <- factor(trainLabels[ind])
  levels <- levels(y_train)
  class <- length(levels)
  y_train <- keras3::to_categorical(as.integer(y_train) - 1L, class)

  if (isTRUE(clear_session)) {
    keras3::clear_session()
    .deepcc_state$session_gen <- .deepcc_state$session_gen + 1L
  }

  init_methods <- "glorot_uniform"
  model <- keras3::keras_model_sequential()
  input_layer <- keras3::keras_input(shape = ncol(x_train))
  output_layer <- input_layer |>
    keras3::layer_dense(units = 1024, activation = activation_func, kernel_initializer = init_methods) |>
    keras3::layer_batch_normalization() |>
    keras3::layer_gaussian_dropout(rate = dropout) |>
    keras3::layer_dense(units = 256, activation = activation_func, kernel_initializer = init_methods) |>
    keras3::layer_batch_normalization() |>
    keras3::layer_gaussian_dropout(rate = dropout) |>
    keras3::layer_dense(units = 64, activation = activation_func, kernel_initializer = init_methods) |>
    keras3::layer_batch_normalization() |>
    keras3::layer_gaussian_dropout(rate = dropout) |>
    keras3::layer_dense(units = 64, activation = activation_func, kernel_initializer = init_methods) |>
    keras3::layer_batch_normalization() |>
    keras3::layer_gaussian_dropout(rate = dropout) |>
    keras3::layer_dense(units = 10, activation = activation_func, kernel_initializer = init_methods) |>
    keras3::layer_batch_normalization() |>
    keras3::layer_gaussian_dropout(rate = dropout) |>
    keras3::layer_dense(units = class, activation = 'softmax')
  model <- keras3::keras_model(inputs = input_layer, outputs = output_layer)

  model <- keras3::compile(model,
    loss = "categorical_crossentropy",
    optimizer = keras3::optimizer_adam(learning_rate = 0.001, beta_1 = 0.9, beta_2 = 0.999),
    metrics = c('accuracy')
  )

  history <- keras3::fit(model,
    x_train, y_train,
    epochs = epochs, batch_size = 1024,
    validation_split = validation_split,
    verbose = 0
  )

  model <- keras3::compile(model,
    loss = "categorical_crossentropy",
    optimizer = keras3::optimizer_sgd(learning_rate = 1e-05, momentum = 0.9),
    metrics = c('accuracy')
  )

  history <- keras3::fit(model,
    x_train, y_train,
    epochs = epochs, batch_size = 1024,
    validation_split = validation_split,
    verbose = 0
  )

  list(
    classifier = model,
    levels = levels,
    feature_names = feature_names,
    session_gen = .deepcc_state$session_gen
  )
}

#' Save DeepCC Model
#'
#' @param deepcc_model a trained DeepCC model
#' @param prefix file path prefix; outputs \code{prefix.hdf5} and \code{prefix.RData}
#' @export
save_DeepCC_model <- function(deepcc_model, prefix) {
  keras3::save_model(deepcc_model$classifier, paste0(prefix, ".hdf5"))
  levels <- deepcc_model$levels
  feature_names <- deepcc_model$feature_names
  save(levels, feature_names, file = paste0(prefix, ".RData"))
}

#' Load DeepCC Model
#'
#' Loads a saved DeepCC model. Models trained under Keras 2 before the
#' keras3 migration are rebuilt from their recorded architecture, so the
#' published pre-trained models keep working. Both the new format (with
#' `feature_names` metadata) and the legacy 0.1.1 format are supported.
#'
#' @param prefix file path prefix
#' @return a DeepCC model with \code{classifier}, \code{levels}, and
#'   optionally \code{feature_names}
#' @seealso [save_DeepCC_model()] to write a model in the current format
#' @export
load_DeepCC_model <- function(prefix){
  load(file = paste0(prefix, ".RData"))
  classifier <- loadClassifierAnyFormat(paste0(prefix, ".hdf5"))
  model <- list(
    classifier = classifier,
    levels = levels,
    session_gen = .deepcc_state$session_gen
  )
  if (exists("feature_names", envir = environment())) {
    fn <- get("feature_names", envir = environment())
    if (!is.null(fn)) model$feature_names <- fn
  }
  model
}

#' Get DeepCC Labels
#'
#' This function classifys new data set using trained DeepCC model.
#'
#' @param DeepCCModel a trained DeepCC model
#' @param newData a data.frame containing functional spectra of new data (each presnets one sample)
#' @param cutoff a numeric indicating cutoff of poster probability
#' @param prob_mode a logical flag; if TRUE, return a data.frame with labels and
#'   probabilities (note: \code{Probability} is rounded to 3 decimal places for
#'   display, while \code{cutoff} is evaluated against the unrounded probability)
#' @param prob_raw a logical flag; if TRUE and prob_mode is TRUE, return the raw probability matrix
#' @return a character vector containing lables of training data
#' @export
get_DeepCC_label <- function(DeepCCModel, newData, cutoff = 0.5, prob_mode = FALSE, prob_raw = FALSE)
{
  checkDeepCCSession(DeepCCModel)
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff)) {
    stop("cutoff must be a single finite numeric value.", call. = FALSE)
  }
  newData <- alignNewData(DeepCCModel, newData)
  res <- stats::predict(DeepCCModel$classifier, as.matrix(newData))
  predicted <- apply(res, 1, function(z) {
    if (length(z) == 0L || any(!is.finite(z))) {
      NA_integer_
    } else if (max(z) >= cutoff) {
      which.max(z)
    } else {
      NA_integer_
    }
  })
  pred <- factor(predicted, levels = seq_along(DeepCCModel$levels),
                 labels = DeepCCModel$levels)
  if (prob_mode) {
    max_prob <- apply(res, 1, function(z) {
      if (length(z) == 0L || any(!is.finite(z))) NA_real_ else max(z)
    })
    pred <- data.frame(DeepCC = as.character(pred),
                       Probability = round(max_prob, digits = 3))
  }
  if (prob_mode && prob_raw) {
    pred <- res
  }
  pred
}

#' Get DeepCC Prob Matrix
#'
#' @param DeepCCModel a trained DeepCC model
#' @param newData a data.frame containing functional spectra of new data
#' @return a matrix containing class probabilities for each sample
#' @export
get_DeepCC_prob <- function(DeepCCModel, newData){
  checkDeepCCSession(DeepCCModel)
  newData <- alignNewData(DeepCCModel, newData)
  res <- stats::predict(DeepCCModel$classifier, as.matrix(newData))
  colnames(res) <- DeepCCModel$levels
  res
}

#' Get DeepCC Features
#'
#' This function obtains DeepCC Features from functional spectra using the
#' second-to-last layer of the classifier in inference mode.
#'
#' @param DeepCCModel a trained DeepCC model
#' @param fs a data.frame containing functional spectra (each row presents one sample)
#' @return a data.frame containing DeepCC Features extracted from the second-to-last layer
#' @export
get_DeepCC_features <- function(DeepCCModel, fs) {
  checkDeepCCSession(DeepCCModel)
  fs <- alignNewData(DeepCCModel, fs)
  model <- DeepCCModel$classifier
  intermediate_layer_model <- keras3::keras_model(inputs = model$input,
                                                  outputs = model$layers[[length(model$layers) - 1]]$output)
  df <- stats::predict(intermediate_layer_model, as.matrix(fs))
  rownames(df) <- rownames(fs)
  df
}

#' Align new data columns to model feature order
#' @noRd
alignNewData <- function(DeepCCModel, newData) {
  if (is.null(DeepCCModel$feature_names)) return(newData)
  if (!is.data.frame(newData) && !is.matrix(newData)) stop("newData must be a data.frame or matrix.")
  if (is.null(colnames(newData))) {
    warning("newData has no column names; using positional order for compatibility.")
    return(newData)
  }
  missing <- setdiff(DeepCCModel$feature_names, colnames(newData))
  if (length(missing)) {
    stop(paste("Missing required features:", paste(utils::head(missing, 10), collapse = ", "),
               if (length(missing) > 10) paste0(" (and ", length(missing) - 10, " more)") else ""))
  }
  newData <- newData[, DeepCCModel$feature_names, drop = FALSE]
  if (is.data.frame(newData)) as.data.frame(newData) else newData
}
