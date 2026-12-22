context("Default number of simulations")

declaration <- randomizr::declare_ra(N = 20, m = 10)
set.seed(343)
dat <- data.frame(Z = randomizr::conduct_ra(declaration))
dat$Y <- 0.5 * dat$Z + rnorm(20)

test_that("the simulations and the observed assignment make 1,000 draws", {
  difference <- function(data) mean(data$Y[data$Z == 1]) - mean(data$Y[data$Z == 0])
  fits <- list(
    conduct_ri(Y ~ Z, declaration = declaration, data = dat),
    conduct_ri(model_1 = Y ~ 1, model_2 = Y ~ Z, declaration = declaration, data = dat),
    conduct_ri(test_function = difference, declaration = declaration, data = dat)
  )
  for (fit in fits) expect_equal(nrow(fit$sims_df), 999)
})

test_that("ri_ci() has the same default as conduct_ri()", {
  interval <- function(...) {
    set.seed(343)
    ri_ci(Y ~ Z, declaration = declaration, data = dat, n_grid = 10, ...)
  }
  # The second call names the default, so a different one in either step differs
  expect_equal(interval(), interval(sims = 999))
  expect_false(isTRUE(all.equal(interval(), interval(sims = 100))))
})
