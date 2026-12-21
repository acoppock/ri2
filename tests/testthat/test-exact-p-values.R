context("Exact p-values in every design")

# The reference p-values are computed here from assignments listed without
# randomizr, each with its probability under the design.

# Every way to assign n units (or clusters) to arms, one per column
all_assignments <- function(n, arms = 0:1) {
  unname(t(as.matrix(expand.grid(rep(list(arms), n)))))
}

independent <- function(z, p) apply(z, 2, function(a) prod(ifelse(a == 1, p, 1 - p)))

# A count at the floor or ceiling of n * p, every set of that size equally likely
fixed_count <- function(z, p) {
  expected <- nrow(z) * p
  low <- floor(expected + 1e-8)
  count <- colSums(z)
  chance <- ifelse(count == low, 1 - (expected - low),
                   ifelse(count == low + 1, expected - low, 0))
  chance / choose(nrow(z), count)
}

within_blocks <- function(z, blocks, p) {
  Reduce(`*`, lapply(names(p), function(b) fixed_count(z[blocks == b, , drop = FALSE], p[[b]])))
}

weighted_difference <- function(y, z, p, treated = 1, control = 0) {
  if (!any(z == treated) || !any(z == control)) return(NA)
  weighted.mean(y[z == treated], 1 / p[z == treated]) -
    weighted.mean(y[z == control], 1 / (1 - p)[z == control])
}

exact_p <- function(statistics, observed, chance) {
  exists <- !is.na(statistics)
  extreme <- abs(statistics[exists]) >= abs(observed) - 1e-9
  sum(chance[exists][extreme]) / sum(chance[exists])
}

Y <- c(1.3, -0.4, 2.2, 0.7, -1.6, 0.1, 3.1, -0.9, 1.8)
clusters <- c(4, 2, 4, 1, 3, 2, 5, 1, 4)
blocks <- c("b", "a", "b", "a", "b", "a", "b", "a", "a")
block_of_cluster <- c("y", "x", "x", "y", "x")
p_cluster <- c(.2, .5, .3, .8, .35)
p_unit <- c(.2, .5, .8, .35, .6, .3, .7)

expect_exact <- function(declaration, z, chance, p) {
  y <- Y[seq_len(nrow(z))]
  statistics <- apply(z, 2, function(a) weighted_difference(y, a, p))
  # A middling estimate, so that the p-value is not at either end
  observed <- which(chance > 0 & !is.na(statistics))
  observed <- observed[order(abs(statistics[observed]))][ceiling(length(observed) * .6)]
  d <- data.frame(Y = y, Z = z[, observed])
  fit <- suppressMessages(conduct_ri(Y ~ Z, declaration = declaration, data = d, sims = 1000))
  expect_equal(tidy(fit)$p.value, exact_p(statistics, statistics[observed], chance))
}

test_that("fixed-count designs", {
  z <- all_assignments(7)
  expect_exact(randomizr::declare_ra(N = 7, prob = .33), z, fixed_count(z, .33), rep(.33, 7))

  z <- all_assignments(9)
  p <- c(a = .3, b = .65)
  expect_exact(randomizr::declare_ra(blocks = blocks, block_prob = unname(p)),
               z, within_blocks(z, blocks, p), unname(p[blocks]))
  p <- c(a = 1 / 5, b = 3 / 4)
  expect_exact(randomizr::declare_ra(blocks = blocks, block_m = c(1, 3)),
               z, within_blocks(z, blocks, p), unname(p[blocks]))
})

test_that("clustered designs", {
  z <- all_assignments(5)
  expect_exact(randomizr::declare_ra(clusters = clusters, prob = .5),
               z[clusters, ], fixed_count(z, .5), rep(.5, 9))
  p <- c(x = .4, y = .5)
  expect_exact(
    randomizr::declare_ra(blocks = block_of_cluster[clusters], clusters = clusters,
                          block_prob = unname(p)),
    z[clusters, ], within_blocks(z, block_of_cluster, p), unname(p[block_of_cluster[clusters]])
  )
})

test_that("simple designs leave out assignments with an empty arm", {
  z <- all_assignments(7)
  expect_exact(randomizr::declare_ra(N = 7, prob = .3, simple = TRUE),
               z, independent(z, .3), rep(.3, 7))
})

test_that("simple designs with unequal probabilities or clusters", {
  # Development builds share a version number, so ask randomizr for a known
  # answer. Without the fix it warns, which R CMD check --as-cran makes an error.
  fixed <- tryCatch(suppressWarnings({
    three <- randomizr::declare_ra(clusters = 1:3, prob_unit = c(.5, .1, .1), simple = TRUE)
    randomizr::obtain_num_permutations(three) == 8 &&
      isTRUE(all.equal(unname(three$probabilities_matrix[, 2]), c(.5, .1, .1)))
  }), error = function(e) FALSE)
  skip_if_not(fixed, "This randomizr lists these designs wrongly")
  z <- all_assignments(7)
  expect_exact(randomizr::declare_ra(N = 7, prob_unit = p_unit, simple = TRUE),
               z, independent(z, p_unit), p_unit)
  z <- all_assignments(5)
  expect_exact(randomizr::declare_ra(clusters = clusters, prob = .3, simple = TRUE),
               z[clusters, ], independent(z, .3), rep(.3, 9))
  expect_exact(randomizr::declare_ra(clusters = clusters, prob_unit = p_cluster[clusters], simple = TRUE),
               z[clusters, ], independent(z, p_cluster), p_cluster[clusters])
})

test_that("a comparison with an empty baseline arm is left out, not relabelled", {
  arms <- c("T1", "T2", "T3")
  z <- all_assignments(5, arms)
  d <- data.frame(Y = Y[1:5], Z = c("T1", "T2", "T3", "T1", "T2"))
  declaration <- randomizr::declare_ra(N = 5, num_arms = 3, simple = TRUE)
  fit <- suppressMessages(conduct_ri(Y ~ Z, declaration = declaration, data = d))
  truth <- sapply(arms[-1], function(arm) {
    # Units in the third arm stay there. Equal probabilities, so equal weights.
    others <- !d$Z %in% c("T1", arm)
    stay <- apply(z, 2, function(a) all(a[others] == d$Z[others]) && all(a[!others] %in% c("T1", arm)))
    z <- z[, stay]
    compare <- function(a) weighted_difference(d$Y, a, rep(.5, 5), arm, "T1")
    exact_p(apply(z, 2, compare), compare(d$Z), rep(1 / ncol(z), ncol(z)))
  })
  expect_equal(tidy(fit)$p.value, unname(truth))
})

simple <- randomizr::declare_ra(N = 6, simple = TRUE)
six <- data.frame(Y = Y[1:6], Z = c(1, 0, 1, 0, 1, 0))

test_that("F-tests, custom statistics, plots, and intervals leave them out too", {
  difference <- function(data) mean(data$Y[data$Z == 1]) - mean(data$Y[data$Z == 0])
  expect_message(ate <- conduct_ri(Y ~ Z, declaration = simple, data = six),
                 "2 of 64 assignments")
  expect_message(custom <- conduct_ri(test_function = difference, declaration = simple, data = six),
                 "2 of 64 assignments")
  expect_message(f <- conduct_ri(model_1 = Y ~ 1, model_2 = Y ~ Z, declaration = simple, data = six),
                 "2 of 64 assignments")
  expect_equal(tidy(custom)$p.value, tidy(ate)$p.value)
  # With two arms and equal weights, F orders assignments as the difference does
  expect_equal(tidy(f)$p.value, tidy(ate)$p.value)

  expect_silent(built <- ggplot2::ggplot_build(plot(ate)))
  expect_equal(sum(built$data[[1]]$count), 1)

  messages <- 0
  interval <- withCallingHandlers(
    ri_ci(Y ~ Z, declaration = simple, data = six, n_grid = 10),
    message = function(m) { messages <<- messages + 1; invokeRestart("muffleMessage") }
  )
  expect_equal(messages, 1)
  expect_false(anyNA(interval))
})

test_that("a statistic that never exists still gives NA", {
  fit <- conduct_ri(test_function = function(data) NA_real_, declaration = simple, data = six)
  expect_true(is.na(tidy(fit)$p.value))
})

test_that("designs whose estimates all exist say nothing", {
  expect_silent(conduct_ri(Y ~ Z, declaration = randomizr::declare_ra(N = 6, m = 3), data = six))
})
