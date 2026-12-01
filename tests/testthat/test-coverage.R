data(lambda, package = "drimmR")
dna <- c("a", "c", "g", "t")

test_that("the estimators of the initial law follow their definitions", {
  seqs <- list(lambda[1:1500], lambda[1501:3000])
  fit <- function(m) suppressWarnings(fitdmm(seqs, 2, 1, dna, init.estim = m))
  words <- as.vector(t(outer(dna, dna, paste0)))   # aa, ac, ..., tt

  # mle: frequencies of the first words of length 2 of the sequences
  first <- vapply(seqs, function(s) paste(s[1:2], collapse = ""), "")
  expect_equal(fit("mle")$init, c(table(factor(first, levels = words))) / 2)
  # prod: products of the frequencies of the states
  f <- c(table(factor(unlist(seqs), levels = dna))) / 3000
  expect_equal(unname(fit("prod")$init), as.vector(t(outer(f, f))))
  # unif
  expect_equal(unname(fit("unif")$init), rep(1 / 16, 16))
  # stationary: stationary law of the words of length 2 at position 1
  xs <- fit("stationary")
  expect_equal(unname(xs$init), unname(getStationaryLaw(xs, pos = 1, internal = TRUE)))
  expect_equal(names(xs$init), words)
})

test_that("models of order 0", {
  z <- dmm(ab, NULL, list(c(0.9, 0.1), c(0.2, 0.8)), order = 0, degree = 1, length = 6)
  P <- function(t) getTransitionMatrix(z, t)[1, ]
  expect_equal(P(3), c(a = 0.55, b = 0.45))

  # probabilities of all the sequences X_0, ..., X_6
  paths <- as.matrix(expand.grid(rep(list(ab), 7), stringsAsFactors = FALSE))
  exact <- apply(paths, 1, function(p) prod(vapply(0:6, function(t) P(t)[[p[t + 1]]], 0)))
  ll <- vapply(seq_len(nrow(paths)), function(i) loglik(z, paths[i, ])[[1]], 0)
  expect_equal(exp(ll), unname(exact))
  expect_equal(sum(exact), 1)

  laws <- t(vapply(0:6, P, numeric(2)))
  expect_equal(unname(getDistribution(z, all.pos = TRUE)), unname(laws))
  expect_equal(unname(getStationaryLaw(z, all.pos = TRUE)), unname(laws))
  expect_equal(unname(distributions(z, 0, 6)[[1]][, ab]), unname(laws))
  expect_equal(unname(word_probability("ab", 2, z)), P(2)[["a"]] * P(3)[["b"]])
  expect_length(simulate(z, seed = 1), 7)
  expect_error(reliability(z, 0, 3, "a"), "not relevant")

  pdf(NULL)
  on.exit(dev.off())
  expect_equal(unname(plot(z, npoints = 7)$values[4, 1, ]), unname(P(3)))
  expect_equal(unname(plot(z, what = "stationary", npoints = 7)$values), unname(laws))
  expect_output(print(summary(z, list(paths[1, ]))), "Goodness of fit")
  expect_output(print(z), "order 0")
})

test_that("getDistribution of order 2 at one position", {
  x <- model_ab2(length = 8)
  d <- getDistribution(x, pos = 5)
  expect_equal(colnames(d), c("aa", "ab", "ba", "bb"))
  expect_equal(as.vector(d), as.vector(x$init %*% getDistribution(x, pos = 5, internal = TRUE)))
  expect_equal(sum(d), 1)
})

test_that("output files and plots", {
  x <- model_ab1(length = 10)
  check_plot <- function(p) {
    for (g in if (inherits(p, "ggplot")) list(p) else p) {
      expect_s3_class(g, "ggplot")
      expect_no_error(ggplot2::ggplot_build(g))
    }
  }
  for (f in list(reliability, availability, maintainability, failureRate)) {
    tf <- tempfile()
    res <- f(x, k1 = 0, k2 = 4, upstates = "a", output_file = tf, plot = TRUE)
    expect_equal(nrow(utils::read.table(tf, header = TRUE)), 5)
    check_plot(res[[2]])
  }
  expect_equal(failureRate(x, 0, 4, "a", failure.rate = NULL)[[1]],
               failureRate(x, 0, 4, "a", failure.rate = "BMP")[[1]])
  for (f in list(distributions, stationary_distributions)) {
    tf <- tempfile()
    res <- f(x, start = 1, end = 5, output_file = tf, plot = TRUE)
    expect_equal(nrow(utils::read.table(tf, header = TRUE)), 5)
    check_plot(res[[2]])
  }
  tf <- tempfile()
  word_probability("ab", 2, x, output_file = tf)
  expect_true(file.exists(tf))
  check_plot(word_probabilities("ab", c(0, 5), x, output_file = tempfile(), plot = TRUE)[[2]])
  check_plot(words_probabilities(c("ab", "ba"), c(0, 5), x, output_file = tempfile(),
                                 plot = TRUE)[[2]])
  s <- c("a", "b", "b", "a", "a", "b", "a")
  check_plot(lengthWord_probabilities(2, s, c(1, 5), x, output_file = tempfile(),
                                      plot = TRUE)[[2]])
})

test_that("summary names the sequences", {
  x <- model_ab1(length = 10)
  sm <- summary(x, list(first = c("a", "b", "a"), second = c("b", "b")))
  expect_equal(rownames(sm$fit), c("first", "second"))
})
