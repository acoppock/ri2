context("Pairwise comparisons hold the other arms fixed")

abc <- LETTERS[1:3]
paste_columns <- function(m) apply(m, 2, paste, collapse = "")

# The design's own assignments that match `z` outside the two arms, reweighted
conditional_design <- function(declaration, z, pair) {
  all <- randomizr::obtain_permutation_matrix(declaration)
  chance <- randomizr::obtain_permutation_probabilities(declaration)
  others <- !z %in% pair
  stay <- chance > 0 &
    apply(all, 2, function(a) all(a[others] == z[others]) && all(a[!others] %in% pair))
  chance <- tapply(chance[stay], paste_columns(all[, stay, drop = FALSE]), sum)
  chance / sum(chance)
}

uneven <- c(.23, .44, .33)
designs <- list(
  complete = randomizr::declare_ra(N = 7, conditions = abc, prob_each = uneven),
  even = randomizr::declare_ra(N = 7, conditions = abc),
  four = randomizr::declare_ra(N = 6, conditions = LETTERS[1:4], prob_each = c(.1, .25, .4, .25)),
  blocked = randomizr::declare_ra(blocks = c(2, 1, 1, 2, 1, 1, 2), conditions = abc, prob_each = uneven),
  clustered = randomizr::declare_ra(clusters = c(3, 1, 1, 2, 5, 4, 4), conditions = abc, prob_each = uneven),
  both = randomizr::declare_ra(
    blocks = c(1, 1, 1, 2, 2, 2, 2, 1), clusters = c(1, 1, 2, 3, 3, 4, 5, 6),
    conditions = abc, prob_each = uneven
  ),
  simple = randomizr::declare_ra(N = 5, conditions = abc, prob_each = uneven, simple = TRUE)
)

test_that("conditional draws follow the design given the other arms", {
  # With two or more units left over, randomizr 2.0.1 lists assignments that it
  # never draws, such as two units in A here, where 0.69 are expected.
  three <- randomizr::obtain_permutation_matrix(
    randomizr::declare_ra(N = 3, conditions = abc, prob_each = uneven)
  )
  if (any(colSums(three == "A") > 1)) designs <- designs[c("complete", "even", "clustered", "simple")]
  set.seed(343)
  for (name in names(designs)) {
    d <- designs[[name]]
    z <- as.character(randomizr::conduct_ra(d))
    while (!all(c("A", "B") %in% z) || !any(z == "C")) z <- as.character(randomizr::conduct_ra(d))
    truth <- conditional_design(d, z, c("A", "B"))
    drawn <- paste_columns(replicate(4000, conduct_conditional_ra(d, z, c("A", "B"))))
    expect_true(all(drawn %in% names(truth)), info = name)
    share <- table(factor(drawn, names(truth))) / 4000
    expect_lt(max(abs(share - truth)), .04)
  }
})

test_that("simple designs use each unit's and each cluster's own probabilities", {
  set.seed(343)
  p <- c(.1, .5, .9)
  d <- randomizr::declare_ra(N = 3, prob_unit = p, simple = TRUE)
  draws <- replicate(4000, conduct_conditional_ra(d, c(0, 1, 1), 0:1))
  expect_lt(max(abs(rowMeans(draws) - p)), .04)

  # Clusters are drawn independently, not as a fixed number of them
  d <- randomizr::declare_ra(clusters = c(1, 1, 2, 3), prob = .5, simple = TRUE)
  draws <- replicate(4000, conduct_conditional_ra(d, c(0, 0, 1, 1), 0:1))
  expect_identical(draws[1, ], draws[2, ])
  expect_lt(abs(mean(colSums(draws[-1, ]) == 3) - 1 / 8), .03)
})

test_that("enumerated and simulated pairwise p-values agree", {
  dat <- data.frame(Y = c(0, 1, 2, 4, 6, 7), Z = rep(abc, each = 2))
  d <- randomizr::declare_ra(N = 6, conditions = abc, m_each = c(2, 2, 2))
  upper <- function(sims) {
    summary(conduct_ri(Y ~ Z, declaration = d, data = dat, sims = sims), p = "upper")$upper_p_value
  }
  # Six ways to divide four units between two arms, one as extreme as observed
  expect_equal(upper(90), c(1, 1) / 6)
  set.seed(343)
  expect_equal(mean(replicate(40, upper(89))), 1 / 6, tolerance = .1)
})

test_that("unequally likely assignments keep their weights within a comparison", {
  d <- designs$complete
  dat <- data.frame(Y = c(1.3, -.4, 2.2, .7, -1.6, .1, 3.1), Z = c("A", "B", "B", "C", "C", "B", "A"))
  fit <- conduct_ri(Y ~ Z, declaration = d, data = dat)
  for (arm in c("B", "C")) {
    chance <- conditional_design(d, dat$Z, c("A", arm))
    effect <- function(z) mean(dat$Y[z == arm]) - mean(dat$Y[z == "A"])
    draws <- vapply(strsplit(names(chance), ""), effect, 1)
    exists <- !is.nan(draws)
    truth <- sum(chance[exists & abs(draws) >= abs(effect(dat$Z)) - 1e-9]) / sum(chance[exists])
    s <- summary(fit)
    expect_equal(s$two_tailed_p_value[s$term == paste0("Z", arm)], truth)
  }
})

test_that("an assignment the design cannot produce is refused", {
  d <- randomizr::declare_ra(N = 6, conditions = abc)
  z <- c("A", "B", "B", "B", "C", "C")
  expect_error(conduct_conditional_ra(d, z, c("A", "C")), "cannot produce")
  expect_error(conduct_ri(Y ~ z, assignment = "z", declaration = d, data = data.frame(Y = 1:6, z)),
               "cannot produce")
})

test_that("a supplied matrix is conditioned on the other arms", {
  dat <- data.frame(Y = c(0, 1, 2, 4, 6, 7), Z = rep(abc, each = 2))
  d <- randomizr::declare_ra(N = 6, conditions = abc, m_each = c(2, 2, 2))
  all <- randomizr::obtain_permutation_matrix(d)
  upper <- function(...) {
    fit <- suppressMessages(conduct_ri(Y ~ Z, data = dat, ...), classes = "ri2_matching_columns")
    summary(fit, p = "upper")$upper_p_value
  }
  # Six ways to divide four units between two arms, one as extreme as observed
  expect_equal(upper(declaration = d, permutation_matrix = all), c(1, 1) / 6)
  expect_equal(upper(permutation_matrix = all), c(1, 1) / 6)
  expect_equal(upper(declaration = randomizr::declare_ra(permutation_matrix = all)), c(1, 1) / 6)
  expect_message(conduct_ri(Y ~ Z, declaration = d, permutation_matrix = all, data = dat),
                 "ZB: uses the 6 of 90 columns", class = "ri2_matching_columns")

  # Repeated columns count as often as they appear
  observed <- which(paste_columns(all) == paste(dat$Z, collapse = ""))
  expect_equal(upper(declaration = d, permutation_matrix = all[, c(seq_len(90), observed)]),
               c(2, 2) / 7)

  # F-tests use every column
  f <- conduct_ri(model_1 = Y ~ 1, model_2 = Y ~ Z, declaration = d,
                  permutation_matrix = all, data = dat)
  expect_equal(nrow(f$sims_df), 90)
})

test_that("a supplied matrix with no matching column is refused", {
  z <- rep(abc, each = 2)
  dat <- data.frame(Y = 1:6, Z = z)
  d <- randomizr::declare_ra(N = 6, conditions = abc, m_each = c(2, 2, 2))
  expect_error(conduct_ri(Y ~ Z, declaration = d, permutation_matrix = cbind(rev(z)), data = dat),
               "ZB: no column of the permutation matrix")
})

test_that("a two-arm trial uses every column, logical or not", {
  dat <- data.frame(Y = 1:6, Z = c(1, 1, 0, 0, 0, 1))
  d <- randomizr::declare_ra(N = 6, m = 3)
  all <- randomizr::obtain_permutation_matrix(d)
  for (z in list(dat$Z, dat$Z == 1)) {
    dat$Z <- z
    for (m in list(all, all == 1)) {
      expect_silent(fit <- conduct_ri(Y ~ Z, declaration = d, permutation_matrix = m, data = dat))
      expect_equal(nrow(fit$sims_df), 20)
    }
  }
  dat$Z <- dat$Z == 1
  d <- randomizr::declare_ra(N = 6, m = 3, conditions = c(FALSE, TRUE))
  expect_equal(nrow(conduct_ri(Y ~ Z, declaration = d, data = dat)$sims_df), 20)
})
