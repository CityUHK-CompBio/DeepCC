test_that("legacy and batch enrichment kernels agree on degenerate nh and nr cases", {
  # nh == 1 at zero value (nr == 0) previously returned -0.5 in legacy kernel
  expect_equal(DeepCC:::calcEnrichmentScoreCPP(c(0L, 1L, 0L), c(1, 0, -1), 1), 0)
  # nh == N previously divided by zero in both kernels
  expect_equal(DeepCC:::calcEnrichmentScoreCPP(c(1L, 1L, 1L), c(1, 0, -1), 1), 0)

  eps <- matrix(c(1, 0, -1, 1, 2, 3), nrow = 2, byrow = TRUE)
  colnames(eps) <- c("G1", "G2", "G3")
  rownames(eps) <- c("S1", "S2")
  geneSets <- list(zeroHit = "G2", allHits = c("G1", "G2", "G3"))

  got <- getFunctionalSpectra(as.data.frame(eps), geneSets = geneSets, scale = FALSE)
  expect_equal(got["S1", "zeroHit"], 0)
  expect_equal(got["S1", "allHits"], 0)
  expect_equal(got["S2", "allHits"], 0)
})

test_that("getFunctionalSpectra turns all-NA duplicate columns into NA rather than -Inf", {
  eps <- data.frame(G1 = c(1, NA_real_), G1b = c(2, NA_real_), G2 = c(0, 1), G3 = c(-1, 2))
  colnames(eps) <- c("G1", "G1", "G2", "G3")
  got <- expect_silent(
    getFunctionalSpectra(eps, geneSets = list(setA = c("G1", "G2")), scale = FALSE)
  )
  expect_true(all(is.finite(as.matrix(got))))
})

test_that("get_DeepCC_label handles non-finite probabilities without crashing", {
  fake_model <- list(
    classifier = structure(list(), class = "fake_deepcc_clf"),
    levels = c("A", "B"),
    session_gen = DeepCC:::.deepcc_state$session_gen
  )
  testthat::local_mocked_bindings(
    predict = function(object, newdata, ...) {
      matrix(c(NaN, 0.5, 0.4996, 0.5004, 0.8, 0.2), nrow = 3, byrow = TRUE)
    },
    .package = "stats"
  )

  dat <- matrix(0, nrow = 3, ncol = 2)
  res <- get_DeepCC_label(fake_model, dat, cutoff = 0.5, prob_mode = TRUE)
  expect_true(is.na(res$DeepCC[1]))
  expect_true(is.na(res$Probability[1]))
  expect_equal(res$DeepCC[2], "B")
  expect_equal(res$DeepCC[3], "A")
  expect_error(get_DeepCC_label(fake_model, dat, cutoff = NaN), "cutoff")
})

test_that("session generation check rejects stale model handles after clear_session", {
  state <- get(".deepcc_state", envir = asNamespace("DeepCC"))
  old_gen <- state$session_gen
  on.exit(state$session_gen <- old_gen, add = TRUE)

  stale <- list(
    classifier = structure(list(), class = "fake_deepcc_clf"),
    levels = c("A", "B"),
    session_gen = old_gen
  )
  expect_silent(DeepCC:::checkDeepCCSession(stale))

  state$session_gen <- old_gen + 1L
  expect_error(DeepCC:::checkDeepCCSession(stale), "session generation")
  expect_identical(formals(train_DeepCC_model)$clear_session, FALSE)
})
