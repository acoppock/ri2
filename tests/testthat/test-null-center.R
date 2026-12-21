three_arms <- data.frame(
  Y = c(0, 1, 2, 4, 6, 7),
  Z = factor(rep(LETTERS[1:3], each = 2))
)
decl <- randomizr::declare_ra(N = 6, conditions = LETTERS[1:3], m_each = c(2, 2, 2))

test_that("each arm is measured from its own null", {
  fit <- conduct_ri(Y ~ Z, declaration = decl, data = three_arms, sharp_hypothesis = c(1, 5))
  # The reference distribution computed without ri2
  Z_all <- randomizr::obtain_permutation_matrix(decl)
  shift <- c(A = 0, B = 1, C = 5)
  Y0 <- three_arms$Y - shift[as.character(three_arms$Z)]
  by_hand <- function(arm) {
    effect <- function(z) {
      y <- Y0 + shift[z]
      mean(y[z == arm]) - mean(y[z == "A"])
    }
    # Units in the third arm stay there
    others <- !three_arms$Z %in% c("A", arm)
    stay <- apply(Z_all, 2, function(a) {
      all(a[others] == three_arms$Z[others]) && all(a[!others] %in% c("A", arm))
    })
    draws <- apply(Z_all[, stay], 2, effect)
    observed <- effect(as.character(three_arms$Z))
    mean(abs(draws - shift[arm]) >= abs(observed - shift[arm]) - 1e-8)
  }
  expect_equal(summary(fit)$two_tailed_p_value, c(by_hand("B"), by_hand("C")))
  extreme <- plot(fit)$data
  expect_equal(
    unname(vapply(split(extreme$extreme, extreme$term), mean, 1)),
    c(by_hand("B"), by_hand("C"))
  )
})

test_that("an F-test uses the upper tail under any null", {
  fit <- conduct_ri(
    model_1 = Y ~ 1, model_2 = Y ~ Z, declaration = decl, data = three_arms,
    sharp_hypothesis = 50
  )
  expect_equal(
    summary(fit)$two_tailed_p_value,
    summary(fit, p = "upper")$upper_p_value
  )
})
