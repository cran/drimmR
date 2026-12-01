data(lambda, package = "drimmR")
dna <- c("a", "c", "g", "t")

test_that("fit.method = 'mean' averages the estimators of sequences of different lengths", {
  s1 <- lambda[1:2000]
  s2 <- lambda[3001:4200]
  fit_mean <- fitdmm(list(s1, s2), 1, 1, dna, init.estim = "freq", fit.method = "mean")
  f1 <- fitdmm(s1, 1, 1, dna, init.estim = "freq")
  f2 <- fitdmm(s2, 1, 1, dna, init.estim = "freq")
  expect_equal(fit_mean$length, length(s1) - 1)
  expect_equal(fit_mean$matrices, Map(function(a, b) (a + b) / 2, f1$matrices, f2$matrices))
})

test_that("dmm checks its arguments", {
  M <- matrix(c(0.9, 0.1, 0.4, 0.6), 2, byrow = TRUE)
  expect_error(dmm(c("a", "a"), "unif", list(M, M), 1, 1, 10), "unique")
  expect_error(dmm(c("a", "b"), "unif", list(M), 1, 1, 10), "degree \\+ 1")
  expect_error(dmm(c("a", "b"), "unif", list(M, M[1, , drop = FALSE]), 1, 1, 10), "dimension")
  expect_error(dmm(c("a", "b"), "unif", list(M, M * 2), 1, 1, 10), "between")
  expect_error(dmm(c("a", "b"), "unif", list(M, M / 2), 1, 1, 10), "stochastic")
  expect_error(dmm(c("a", "b"), c(0.5, 0.6), list(M, M), 1, 1, 10), "sum")
  expect_error(dmm(c("a", "b"), "unif", list(M, M), 1, 1, 10.5), "length")
})

test_that("simulate gives a complete sequence X_0, ..., X_n by default", {
  expect_length(simulate(model_ab1(length = 8), seed = 1), 9)
})

test_that("negative estimated probabilities give a clear warning", {
  neg <- matrix(c(1.2, -0.2, -0.2, 1.2), 2)
  expect_warning(drimmR:::.correct(neg, 1, c("a", "b")),
                 "2 negative estimated probabilities \\(minimum -0.2\\) set to 0")
})

test_that("names, data and citation", {
  x <- model_ab1(length = 10)
  wp <- words_probabilities(c("ab", "ba"), c(0, 3), x)[[1]]
  expect_equal(colnames(wp), c("position", "probability word 'ab'", "probability word 'ba'"))
  expect_type(lambda, "character")
  expect_length(lambda, 48502)
  expect_length(citation("drimmR"), 3)
})

test_that("unnamed rows and initial law follow the order of the states given by the user", {
  # states given as ("u", "d"): rows, columns and initial law in this order
  P <- matrix(c(0.95, 0.05,
                0.60, 0.40), 2, byrow = TRUE)
  x <- dmm(c("u", "d"), init = c(0.9, 0.1), matrices = list(P, P), order = 1, length = 10)
  expect_equal(x$states, c("d", "u"))
  expect_equal(x$matrices$Pi0["u", "u"], 0.95)
  expect_equal(x$matrices$Pi0["d", "u"], 0.60)
  expect_equal(x$init[["u"]], 0.9)
  # the same model given with sorted states
  y <- dmm(c("d", "u"), init = c(0.1, 0.9),
           matrices = rep(list(matrix(c(0.40, 0.60, 0.05, 0.95), 2, byrow = TRUE)), 2),
           order = 1, length = 10)
  expect_equal(x$matrices, y$matrices)
  expect_equal(x$init, y$init)
  # order 2: words built from ("u", "d") are uu, ud, du, dd
  x2 <- dmm(c("u", "d"), init = c(0.4, 0.3, 0.2, 0.1),
            matrices = list(matrix(c(0.9, 0.1), 4, 2, byrow = TRUE),
                            matrix(c(0.9, 0.1), 4, 2, byrow = TRUE)), order = 2, length = 10)
  expect_equal(x2$init[c("uu", "ud", "du", "dd")], c(uu = 0.4, ud = 0.3, du = 0.2, dd = 0.1))
  # unnamed custom initial law in fitdmm
  s <- c("u", "d", "u", "u", "d", "d", "u", "u", "u", "d")
  expect_equal(fitdmm(s, 1, 1, c("u", "d"), init.estim = c(0.7, 0.3))$init[["u"]], 0.7)
})
