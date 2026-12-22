#' Conduct Randomization Inference
#'
#' This function makes it easy to conduct three kinds of randomization inference.
#'
#' 1. Conduct hypothesis tests under the sharp null when the test statistic is the difference-in-means or covariate-adjusted average treatment effect estimate.
#' 2. Conduct "ANOVA" style hypothesis tests, where the f-statistic from two nested models is the test statistic. This procedure is especially helpful when testing interaction terms under null of constant effects.
#' 3. Arbitrary (scalar) test statistics
#'
#' @details
#' In a trial with three or more arms, \code{formula} gives one test per comparison with the baseline condition. Each test uses only assignments that leave the units of every other arm where they are, whether the assignments are simulated, all listed, or columns of a supplied \code{permutation_matrix}. F-tests and test functions use every assignment.
#'
#' A simulated p-value is the share of simulated estimates at least as extreme as the observed one. It estimates the exact p-value, the one that all possible assignments would give.
#'
#' The default is 999 simulations rather than 1,000 because the observed assignment is itself a draw from the design. Under the sharp null, the observed estimate is equally likely to fall anywhere in the ranking of all 1,000. Rejecting when the p-value is at most 0.05 then happens at most 50 times in 1,000, which is 5\%. With 1,000 simulations it can happen 51 times in 1,001, slightly more than 5\%. The same holds at 0.10, 0.01, and 0.001. If you change \code{sims}, choose one less than a round number, such as 4999 or 9999. More simulations make the p-value more precise.
#'
#' A simulated p-value can be exactly 0, when no simulated estimate is as extreme as the observed one. The p-value is then small, not zero. Counting the observed assignment as one of the draws gives (H + 1)/(B + 1) for H extreme estimates in B simulations. That is the p-value of an exact rank test: it is never 0, and the test is valid for any number of simulations. \code{conduct_ri()} reports H/B.
#'
#' @param formula an object of class formula, as in \code{\link{lm}}. Use formula when conducting significance tests of an Average Treatment Effect estimate under a sharp null hypothesis. For the difference-in-means estimate, do not include covariates. For the OLS covariate-adjusted estimate, include covariates. Transformations of the outcome variable such as \code{log(Y) ~ Z} are supported.
#' @param model_1 an object of class formula, as in \code{\link{lm}}. Models 1 and 2 must be "nested." model_1 should be the "restricted" model and model_2 should be the "unrestricted" model.
#' @param model_2 an object of class formula, as in \code{\link{lm}}. Models 1 and 2 must be "nested." model_1 should be the "restricted" model and model_2 should be the "unrestricted" model.
#' @param test_function A function that takes data and returns a scalar test statistic.
#' @param assignment a character string that indicates which variable is randomly assigned. Defaults to "Z".
#' @param outcome a character string that indicates which variable is the outcome variable. Defaults to NULL.
#' @param declaration A random assignment declaration, created by \code{\link[randomizr]{declare_ra}}.
#' @param potential_outcomes an optional character vector naming one column of \code{data} per treatment condition, giving each unit's hypothesized outcome under that condition. Columns are matched to conditions in sorted order. Supplying this states the sharp hypothesis directly and allows hypothesized effects that vary across units, which \code{sharp_hypothesis} cannot express. Each unit's observed outcome must be preserved in the column matching the condition it was actually assigned to; only the other columns are hypothesized counterfactuals. Cannot be combined with a non-zero \code{sharp_hypothesis}.
#' @param sharp_hypothesis either a numeric scalar or a numeric vector of length k - 1, where k is the number of treatment conditions. In a two-arm trial, this number is the hypothesized difference between the treated and untreated potential outcomes for each unit. In a multi-arm trial, each number in the vector is the hypothesized difference in potential outcomes between the baseline condition and each successive treatment condition.
#' @param studentize logical, defaults to FALSE. Should the test statistic be the t-ratio rather than the estimated ATE? T-ratios will be calculated using HC2 robust standard errors, or CR2 clustered standard errors when \code{clusters} is specified.
#' @param IPW logical, defaults to TRUE. Should inverse probability weights be calculated?
#' @param sampling_weights a character string indicating which variable in \code{data} contains sampling weights. Sampling weights are fixed across permutations (they reflect the sampling design, not the assignment). When combined with \code{IPW = TRUE}, sampling and inverse probability weights are multiplied together.
#' @param clusters a character string indicating which variable in \code{data} contains the cluster IDs. When supplied with \code{studentize = TRUE}, CR2 clustered standard errors are used instead of HC2.
#' @param permutation_matrix An optional matrix of random assignments, typically created by \code{\link[randomizr]{obtain_permutation_matrix}}. Every column gets equal weight, so the columns should be draws from the design, or a list of all its assignments when they are equally likely. When the assignments are not equally likely, supply only \code{declaration} and set \code{sims} to at least the number of possible assignments: each one is then weighted by its probability. In a trial with three or more arms, a comparison uses only the columns with the same units in the other arms as the observed assignment. Few random draws match, and it is an error if none does, so supply only \code{declaration} when \code{\link[randomizr]{declare_ra}} can describe the design.
#' @param data A data.frame.
#' @param sims the number of simulations. Defaults to 999, which together with the observed assignment makes 1,000: see Details for why that matters. Assignments for which the estimate does not exist, such as those that leave an arm empty, are left out of the p-value, with a message. If \code{sims} is at least the number of possible assignments, all of them are used and the p-value is exact. See Details.
#' @param progress_bar logical, defaults to FALSE. Should a progress bar be displayed in the console?
#' @param p Should "two-tailed", "upper", or "lower" p-values be reported? Defaults to "two-tailed". For two-tailed p-values, whether or not a simulated value is as large or larger than the observed value is determined with respect to the distance to the sharp null.
#'
#' @export
#'
#' @importFrom randomizr declare_ra conduct_ra obtain_condition_probabilities
#' @importFrom estimatr lm_robust_fit tidy
#'
#' @examples
#'
#' # Data from Gerber and Green Table 2.2
#'
#' table_2.2 <-
#'     data.frame(d = c(1, 0, 0, 0, 0, 0, 1),
#'                y = c(15, 15, 20, 20, 10, 15, 30))
#'
#' ## Declare randomization procedure
#' declaration <- randomizr::declare_ra(N = 7, m = 2)
#'
#' ## Conduct Randomization Inference
#' out <- conduct_ri(y ~ d,
#'                   declaration = declaration,
#'                   assignment = "d",
#'                   sharp_hypothesis = 0,
#'                   data = table_2.2)
#'
#' summary(out)
#' plot(out)
#' tidy(out)
#'
#' # Using a custom permutation matrix
#'
#' permutation_matrix <-
#'  matrix(c(0, 0, 0, 0, 0, 0, 1,
#'           0, 0, 0, 0, 0, 1, 0,
#'           0, 0, 0, 0, 1, 0, 0,
#'           0, 0, 0, 1, 0, 0, 0,
#'           0, 0, 1, 0, 0, 0, 0,
#'           0, 1, 0, 0, 0, 0, 0,
#'           1, 0, 0, 0, 0, 0, 0),
#'         ncol = 7)
#'
#' conduct_ri(y ~ d, assignment = "d", data = table_2.2,
#'            permutation_matrix = permutation_matrix)
#'
#'
#' # Randomization Inference for an Interaction
#'
#' N <- 100
#' declaration <- randomizr::declare_ra(N = N, m = 50)
#'
#' Z <- randomizr::conduct_ra(declaration)
#' X <- rnorm(N)
#' Y <- .9 * X + .2 * Z + 1 * X * Z + rnorm(N)
#' dat <- data.frame(Y, X, Z)
#'
#' ate_obs <- coef(lm(Y ~ Z, data = dat))[[2]]
#'
#' out <-
#'   conduct_ri(
#'     model_1 = Y ~ Z + X,
#'     model_2 = Y ~ Z + X + Z * X,
#'     declaration = declaration,
#'     assignment = "Z",
#'     sharp_hypothesis = ate_obs,
#'     data = dat, sims = 100
#'   )
#'
#' plot(out)
#' summary(out)
#'
#' # Randomization Inference for arbitrary test statistics
#'
#' N <- 100
#' declaration <- randomizr::declare_ra(N = N, m = 50)
#'
#' Z <- randomizr::conduct_ra(declaration)
#' X <- rnorm(N)
#' Y <- .9 * X + .2 * Z + rnorm(N)
#' dat <- data.frame(Y, X, Z)
#'
#' balance_fun <- function(data) {
#'     f_stat <- summary(lm(Z ~ X, data = data))$f[1]
#'     names(f_stat) <- NULL
#'     return(f_stat)
#' }
#'
#' out <-
#'   conduct_ri(
#'     test_function = balance_fun,
#'     declaration = declaration,
#'     assignment = "Z",
#'     sharp_hypothesis = 0,
#'     data = dat, sims = 100
#'   )
#'
#' plot(out)
#' summary(out)
#' tidy(out)
#'
conduct_ri <- function(formula = NULL,
                       model_1 = NULL,
                       model_2 = NULL,
                       test_function = NULL,
                       assignment = "Z",
                       outcome = NULL,
                       declaration = NULL,
                       sharp_hypothesis = 0,
                       potential_outcomes = NULL,
                       studentize = FALSE,
                       IPW = TRUE,
                       sampling_weights = NULL,
                       clusters = NULL,
                       permutation_matrix = NULL,
                       data,
                       sims = 999,
                       progress_bar = FALSE,
                       p = "two-tailed") {

  if (is.null(declaration) && is.null(permutation_matrix)) {
    stop("Please supply either a random assignment declaration or a permutation matrix.")
  }
  if (is.null(declaration) && !is.null(permutation_matrix)) {
    declaration <- randomizr::declare_ra(permutation_matrix = permutation_matrix)
    permutation_matrix <- NULL
  }
  if (!assignment %in% names(data)) {
    stop("Assignment variable '", assignment, "' not found in data.")
  }
  # A logical assignment column (Z <- conduct_ra(...) == 1) has conditions FALSE
  # and TRUE, but a default two-arm declaration names its conditions 0 and 1, so
  # every lookup of "prob_FALSE" in the declaration failed. Treat it as the 0/1
  # column it stands for. A declaration made with conditions = c(FALSE, TRUE)
  # already matches and is left alone.
  if (is.logical(data[[assignment]]) &&
      all(c(0, 1) %in% declaration$conditions)) {
    data[[assignment]] <- as.integer(data[[assignment]])
  }
  if (!is.null(potential_outcomes) && any(sharp_hypothesis != 0)) {
    stop(
      "Supply either potential_outcomes or a non-zero sharp_hypothesis, not both.\n",
      "The potential outcome columns already state the sharp hypothesis in full."
    )
  }

  if (!is.null(permutation_matrix)) {
    warn_if_unweighted(permutation_matrix, declaration)
  }

  # Case 1: ATE ----
  if (!is.null(formula)) {
    ri_out <- conduct_ri_ATE(
      formula           = formula,
      assignment        = assignment,
      declaration       = declaration,
      sharp_hypothesis  = sharp_hypothesis,
      potential_outcomes = potential_outcomes,
      studentize        = studentize,
      IPW               = IPW,
      sampling_weights  = sampling_weights,
      clusters          = clusters,
      permutation_matrix = permutation_matrix,
      data              = data,
      sims              = sims,
      progress_bar      = progress_bar
    )
  }

  # Case 2: F-test ----
  if (!is.null(model_1) && !is.null(model_2)) {
    ri_out <- conduct_ri_f(
      model_1           = model_1,
      model_2           = model_2,
      assignment        = assignment,
      declaration       = declaration,
      sharp_hypothesis  = sharp_hypothesis,
      potential_outcomes = potential_outcomes,
      IPW               = IPW,
      sampling_weights  = sampling_weights,
      permutation_matrix = permutation_matrix,
      data              = data,
      sims              = sims,
      progress_bar      = progress_bar
    )
  }

  # Case 3: Arbitrary function ----
  if (!is.null(test_function)) {
    ri_out <- conduct_ri_test_function(
      test_function     = test_function,
      assignment        = assignment,
      outcome           = outcome,
      declaration       = declaration,
      sharp_hypothesis  = sharp_hypothesis,
      potential_outcomes = potential_outcomes,
      sampling_weights  = sampling_weights,
      permutation_matrix = permutation_matrix,
      data              = data,
      sims              = sims,
      progress_bar      = progress_bar
    )
  }

  if (is.null(formula) &&
      is.null(model_1) && is.null(model_2) &&
      is.null(test_function)) {
    stop("You must specify either a formula, models 1 and 2, or a test function.")
  }

  # Only generated exhaustive matrices have known column probabilities.
  # User matrices encode mass by multiplicity. Simulated columns are draws.
  if (is.null(permutation_matrix) && !inherits(declaration, "ra_custom") &&
      randomizr::obtain_num_permutations(declaration) <= sims) {
    mass <- randomizr::obtain_permutation_probabilities(declaration)
    if (!length(mass) || any(!is.finite(mass)) || any(mass < 0) ||
        abs(sum(mass) - 1) > 1e-8)
      stop("Invalid assignment probabilities for the enumerated reference set.")
    # A formula's comparisons each use part of the list; other statistics use it all.
    columns <- ri_out$reference_columns
    if (is.null(columns)) columns <- list(seq_along(mass))
    # Each term is stored in a contiguous block in matrix column order.
    ri_out$assignment_mass <- unlist(lapply(columns, function(kept) {
      as.numeric(mass[kept]) / sum(mass[kept])
    }))
    if (length(ri_out$assignment_mass) != nrow(ri_out$sims_df))
      stop("Invalid assignment probabilities for the enumerated reference set.")
  }
  ri_out$reference_columns <- NULL
  ri_out$p <- p
  ri_out$sharp_hypothesis <- sharp_hypothesis
  # The value two-tailed p-values are measured from. Each arm has its own null.
  # An F-statistic is not an effect, so the hypothesis is not its center.
  ri_out$null_center <- if (!is.null(formula)) {
    terms <- unique(ri_out$sims_df$term)
    rep(sharp_hypothesis, length.out = length(terms))[match(ri_out$sims_df$term, terms)]
  } else if (!is.null(model_1)) {
    0
  } else {
    sharp_hypothesis
  }

  report_missing_estimates(ri_out$sims_df)

  ri_out
}

# Some assignments leave no estimate, as when a simple design puts every unit in
# one arm. p-values are conditional on the estimate existing.
report_missing_estimates <- function(sims_df) {
  for (term in unique(sims_df$term)) {
    missing <- is.na(sims_df$est_sim[sims_df$term == term])
    if (any(missing) && !all(missing)) {
      message(structure(
        class = c("ri2_missing_estimates", "message", "condition"),
        list(message = paste0(
          term, ": ", sum(missing), " of ", length(missing), " assignments give no ",
          "estimate, for example because an arm is empty. The p-value leaves them out.\n"
        ), call = NULL)
      ))
    }
  }
}

# The share of the reference distribution in the tail, among assignments whose
# estimate exists. NA if none does.
tail_probability <- function(extreme, weight) {
  exists <- !is.na(extreme)
  if (!any(exists)) return(NA_real_)
  stats::weighted.mean(extreme[exists], weight[exists])
}

# Compute the "extreme" flag for a given p-value direction.
# A small tolerance handles floating-point near-ties (the observed statistic
# is itself one of the permuted values and should always count as extreme).
ri_extreme <- function(est_sim, est_obs, sharp_hypothesis, p) {
  tol <- sqrt(.Machine$double.eps)
  if (p == "two-tailed") {
    abs(est_sim - sharp_hypothesis) >=
      abs(est_obs - sharp_hypothesis) - tol * (abs(est_obs - sharp_hypothesis) + 1)
  } else if (p == "lower") {
    est_sim <= est_obs + tol * (abs(est_obs) + 1)
  } else if (p == "upper") {
    est_sim >= est_obs - tol * (abs(est_obs) + 1)
  } else {
    stop('p must be "two-tailed" (the default), "lower", or "upper".')
  }
}

# A matrix listing each assignment once says nothing about how likely each is.
# Repeated columns mean draws, or multiplicity standing in for probability.
warn_if_unweighted <- function(permutation_matrix, declaration) {
  if (inherits(declaration, "ra_custom") ||
      ncol(permutation_matrix) != randomizr::obtain_num_permutations(declaration) ||
      anyDuplicated(permutation_matrix, MARGIN = 2)) {
    return(invisible())
  }
  mass <- randomizr::obtain_permutation_probabilities(declaration)
  if (diff(range(mass)) > 1e-8 * max(mass)) {
    warning(warningCondition(
      paste0(
        "`permutation_matrix` lists every assignment once, but this declaration ",
        "does not make them equally likely, and each column gets equal weight. ",
        "For exact p-values, drop `permutation_matrix` and set `sims` to at least ",
        ncol(permutation_matrix), "."
      ),
      class = "ri2_unweighted_matrix"
    ))
  }
}

#' @export
#' @import ggplot2
plot.ri2 <- function(x, p = NULL, ...) {
  if (is.null(p)) p <- x$p
  x$sims_df$extreme <- ri_extreme(
    x$sims_df$est_sim, x$sims_df$est_obs, x$null_center, p
  )

  summary_df <- do.call(rbind, lapply(
    split(x$sims_df, x$sims_df$term),
    function(dat) data.frame(est_obs = unique(dat$est_obs), Estimate = "Observed Value")
  ))
  summary_df$term <- rownames(summary_df)

  # Bins are chosen per panel, so divide by the number of terms rather than by
  # the total row count: the plot facets by term, and each facet shows only its
  # own simulations. geom_histogram() also requires a whole number.
  n_terms <- length(unique(x$sims_df$term))
  n_bins <- max(30, floor(nrow(x$sims_df) / n_terms / 20))

  x$sims_df$ri_weight <- if (is.null(x$assignment_mass)) 1 else x$assignment_mass
  x$sims_df <- x$sims_df[!is.na(x$sims_df$est_sim), ]
  if (!is.null(x$assignment_mass)) {
    x$sims_df$ri_weight <- x$sims_df$ri_weight /
      stats::ave(x$sims_df$ri_weight, x$sims_df$term, FUN = sum)
  }
  ggplot(x$sims_df, aes(x = est_sim, fill = extreme, weight = ri_weight)) +
    geom_histogram(bins = n_bins) +
    geom_vline(
      data = summary_df,
      aes(xintercept = est_obs, linetype = Estimate, colour = Estimate),
      show.legend = TRUE
    ) +
    scale_fill_manual(
      values = c("FALSE" = "grey80", "TRUE" = "steelblue3"),
      guide  = "none"
    ) +
    xlab("Simulated Estimates") +
    ylab(if (is.null(x$assignment_mass)) "Count" else "Probability") +
    ggtitle("Randomization Inference") +
    facet_wrap(~ term) +
    theme_bw() +
    theme(legend.position = "bottom", axis.title.y = element_blank())
}

#' @export
print.ri2 <- function(x, p = NULL, ...) {
  print(summary(x, p))
  invisible(summary(x, p))
}

#' @export
#' @importFrom stats quantile
summary.ri2 <- function(object, p = NULL, ...) {
  if (is.null(p)) p <- object$p
  object$sims_df$ri_weight <- if (is.null(object$assignment_mass)) 1 else object$assignment_mass
  object$sims_df$extreme <- ri_extreme(
    object$sims_df$est_sim, object$sims_df$est_obs, object$null_center, p
  )

  return_df <- do.call(rbind, lapply(
    split(object$sims_df, object$sims_df$term),
    function(dat) data.frame(estimate = unique(dat$est_obs), p_value = tail_probability(dat$extreme, dat$ri_weight))
  ))
  return_df$term <- rownames(return_df)
  rownames(return_df) <- NULL
  return_df <- return_df[, c("term", "estimate", "p_value")]

  colnames(return_df)[3] <- switch(p,
    "two-tailed" = "two_tailed_p_value",
    "lower"      = "lower_p_value",
    "upper"      = "upper_p_value"
  )
  return_df
}

#' @export
tidy.ri2 <- function(x, ...) {
  ret <- summary(x)
  colnames(ret)[3] <- "p.value"
  ret
}
