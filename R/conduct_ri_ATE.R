#' @importFrom randomizr obtain_permutation_matrix obtain_num_permutations
#' @importFrom estimatr lm_robust_fit
#' @importFrom stats model.matrix.default as.formula model.frame model.response
conduct_ri_ATE <- function(formula,
                           assignment = "Z",
                           declaration,
                           sharp_hypothesis = 0,
                           potential_outcomes = NULL,
                           studentize = FALSE,
                           IPW = TRUE,
                           sampling_weights = NULL,
                           clusters = NULL,
                           permutation_matrix = NULL,
                           data,
                           sims = 1000,
                           progress_bar = FALSE) {

  formula <- as.formula(formula)
  assignment_vec <- data[[assignment]]

  # Input validation ----
  # See the note in conduct_ri_f(): only the assignment column is permuted, so a
  # formula that does not mention it cannot produce a meaningful null.
  if (!assignment %in% all.vars(formula)) {
    stop(
      "The assignment variable '", assignment, "' does not appear in the formula.\n",
      "ri2 permutes only the assignment column, so any column derived from it is ",
      "not recomputed and the null distribution would be degenerate.\n",
      "If your formula uses variables derived from the assignment (for example ",
      "factors derived from a factorial cell variable), derive them inside a ",
      "test_function instead, which sees the permuted assignment on every draw."
    )
  }
  if (anyNA(assignment_vec)) {
    stop("Missing values in assignment variable '", assignment,
         "'. Please remove NA rows before calling conduct_ri().")
  }
  for (v in all.vars(formula[[2]])) {
    if (!v %in% names(data)) stop("Variable '", v, "' not found in data.")
    if (anyNA(data[[v]])) {
      stop("Missing values in '", v,
           "'. Please remove NA rows before calling conduct_ri().")
    }
  }

  # Extract outcome (handles log(Y), sqrt(Y), etc.) and design matrix ----
  mf <- model.frame(formula, data = data)
  outcome_vec <- model.response(mf)
  outcome_name <- names(mf)[1]
  design_matrix <- model.matrix.default(formula, data = data)

  # When the assignment variable enters more than one term (an interaction such
  # as Y ~ Z * X, or Y ~ Z + I(Z^2)), overwriting only the assignment columns
  # would leave the other terms at their observed values, so the design matrix
  # would disagree with itself about what the assignment was. Rebuild it from
  # the permuted data in that case; patch columns in the common single-term
  # case, which is much faster.
  term_labels <- attr(stats::terms(formula, data = data), "term.labels")
  assignment_terms <- vapply(
    term_labels,
    function(label) assignment %in% all.vars(str2lang(label)),
    logical(1)
  )
  rebuild_design <- sum(assignment_terms) > 1

  condition_names <- sort(unique(assignment_vec))

  # Coefficient names ----
  if (is.numeric(assignment_vec)) {
    coefficient_names <- assignment
  } else {
    coefficient_names <- paste0(assignment, condition_names[-1])
  }

  if (length(sharp_hypothesis) != 1 &&
      length(sharp_hypothesis) != length(coefficient_names)) {
    stop(
      "If you supply multiple sharp hypotheses, supply one per treatment condition minus 1 (",
      length(coefficient_names), " required)."
    )
  }
  if (length(sharp_hypothesis) == 1) {
    sharp_hypothesis <- rep(sharp_hypothesis, length(coefficient_names))
  }

  # Potential outcomes under sharp null ----
  pos_mat <- resolve_pos(
    Y = outcome_vec,
    assignment_vec = assignment_vec,
    sharp_hypothesis = sharp_hypothesis,
    potential_outcomes = potential_outcomes,
    data = data
  )

  # SE type — clustering supported when studentize = TRUE ----
  clusters_vec <- if (!is.null(clusters)) data[[clusters]] else NULL
  if (studentize) {
    se_type <- if (!is.null(clusters_vec)) "CR2" else "HC2"
  } else {
    se_type <- "none"
  }

  # Weights function — recomputed for every assignment vector ----
  make_weights <- function(Z_vec) {
    w <- if (IPW) {
      1 / obtain_condition_probabilities(declaration, assignment = Z_vec)
    } else {
      NULL
    }
    if (!is.null(sampling_weights)) {
      sw <- data[[sampling_weights]]
      w <- if (!is.null(w)) w * sw else sw
    }
    w
  }

  # Observed fit ----
  fit_obs <- lm_robust_fit(
    y            = matrix(outcome_vec, dimnames = list(NULL, outcome_name)),
    X            = design_matrix,
    weights      = make_weights(assignment_vec),
    ci           = FALSE,
    cluster      = clusters_vec,
    alpha        = 0.05,
    se_type      = se_type,
    return_vcov  = FALSE,
    try_cholesky = FALSE,
    has_int      = TRUE
  )
  fit_obs <- tidy(fit_obs)

  jx      <- intersect(c("term", "coefficient_name"), names(fit_obs))[1]
  beta_ix <- intersect(c("estimate", "coefficients"),  names(fit_obs))[1]
  se_ix   <- intersect(c("se", "std.error"),            names(fit_obs))[1]

  fit_obs_sub <- fit_obs[fit_obs[[jx]] %in% coefficient_names, , drop = FALSE]
  coefs_obs <- if (studentize) {
    fit_obs_sub[[beta_ix]] / fit_obs_sub[[se_ix]]
  } else {
    fit_obs_sub[[beta_ix]]
  }
  names(coefs_obs) <- coefficient_names
  coefs_obs <- as.list(coefs_obs)

  # Permutation matrix setup ----
  # Listed assignments, whether the design's own or a matrix the user supplied, are
  # shared across arms. Each comparison keeps the ones with the same units in every
  # other arm, which is what the conditional draws do.
  # For the simulated case, generate a fresh conditional-RA matrix per arm so
  # each arm's null distribution is drawn from the correct conditional design.
  null_distributions <- vector("list", length = length(condition_names) - 1)
  names(null_distributions) <- coefficient_names

  # A custom declaration carries the permutation matrix the user supplied, which
  # IS the complete reference set, so it is always the right thing to use however
  # `sims` compares to its width. Without this, a custom matrix wider than `sims`
  # fell through to the conditional path, which has no method for that class.
  listed <- permutation_matrix
  supplied <- !is.null(permutation_matrix) || inherits(declaration, "ra_custom")
  if (is.null(permutation_matrix) &&
      (inherits(declaration, "ra_custom") ||
       sims >= obtain_num_permutations(declaration))) {
    listed <- obtain_permutation_matrix(declaration, maximum_permutations = sims)
  }

  reference_columns <- vector("list", length(condition_names) - 1)

  # Loop over treatment arms vs. baseline ----
  for (i in 2:length(condition_names)) {

    pm_i <- if (!is.null(listed)) {
      kept <- same_other_arms(listed, assignment_vec, condition_names[c(1, i)])
      if (supplied) {
        report_matching_columns(length(kept), ncol(listed), coefficient_names[i - 1])
      } else if (length(kept) == 0) {
        stop("The declaration cannot produce the observed assignment.", call. = FALSE)
      }
      reference_columns[[i - 1]] <- kept
      listed[, kept, drop = FALSE]
    } else {
      draw <- conditional_ra(     # simulated: fresh draws for each arm
        declaration,
        assignment_vec = assignment_vec,
        conditions     = condition_names[c(1, i)]
      )
      replicate(sims, draw())
    }

    ri_function <- function(Z_sim) {
      # The conditional re-randomization returns a factor whose levels are the
      # two arms being compared. The design matrix needs a column for every
      # arm, so give Z_sim the full set of levels: the factor's own levels when
      # the user supplied a factor, and the sorted condition names when the
      # user supplied a character column (which is what read.csv() produces).
      if (is.factor(assignment_vec)) {
        Z_sim <- factor(Z_sim, levels = levels(assignment_vec))
      } else if (!is.numeric(assignment_vec)) {
        Z_sim <- factor(Z_sim, levels = condition_names)
      }

      dm_sim <- if (rebuild_design) {
        data_sim <- data
        data_sim[[assignment]] <- Z_sim
        model.matrix.default(formula, data = data_sim)
      } else {
        dm <- design_matrix
        dm[, coefficient_names] <- model.matrix.default(~ Z_sim)[, -1]
        dm
      }

      outcome_vec_sim <- if (is.null(potential_outcomes) && all(sharp_hypothesis == 0)) {
        outcome_vec
      } else {
        switching_equation(pos_mat = pos_mat, assignment_vec = Z_sim)
      }

      fit_sim <- lm_robust_fit(
        y            = matrix(outcome_vec_sim, dimnames = list(NULL, outcome_name)),
        X            = dm_sim,
        weights      = make_weights(Z_sim),
        ci           = FALSE,
        cluster      = clusters_vec,
        alpha        = 0.05,
        se_type      = se_type,
        return_vcov  = FALSE,
        try_cholesky = FALSE,
        has_int      = TRUE
      )
      fit_sim <- tidy(fit_sim)
      fit_sim <- fit_sim[fit_sim[[jx]] %in% coefficient_names[i - 1], , drop = FALSE]

      coefs_sim <- if (studentize) {
        fit_sim[[beta_ix]] / fit_sim[[se_ix]]
      } else {
        fit_sim[[beta_ix]]
      }
      # With an empty baseline arm the arm indicators sum to the intercept, so the
      # regression drops one and the others are measured against that arm instead.
      if ("(Intercept)" %in% colnames(design_matrix) &&
          !any(Z_sim == condition_names[1])) {
        coefs_sim <- NA_real_
      }
      names(coefs_sim) <- coefficient_names[i - 1]
      coefs_sim
    }

    null_distributions[[i - 1]] <- if (progress_bar) {
      pbapply::pbapply(pm_i, 2, ri_function)
    } else {
      apply(pm_i, 2, ri_function)
    }
  }

  sims_list <- mapply(
    FUN      = data.frame,
    est_sim  = null_distributions,
    est_obs  = coefs_obs,
    SIMPLIFY = FALSE
  )

  sims_df <- do.call("rbind", sims_list)
  sims_df$term <- rep(names(sims_list), vapply(sims_list, nrow, integer(1)))

  if (studentize) {
    sims_df$term <- paste0(sims_df$term, " (studentized)")
  }

  structure(
    list(sims_df = sims_df, reference_columns = reference_columns),
    class = "ri2"
  )
}

# A supplied matrix may hold few columns that match the observed assignment outside
# the two arms, or none, and the p-value can be no finer than their number allows.
report_matching_columns <- function(kept, supplied, term) {
  if (kept == 0) {
    stop(
      term, ": no column of the permutation matrix has the same units in the other ",
      "arms as the observed assignment, so there is nothing to compare it with.\n",
      "Supply only `declaration`, which re-randomizes the two arms directly, or a ",
      "matrix with more columns.",
      call. = FALSE
    )
  }
  if (kept < supplied) {
    message(structure(
      class = c("ri2_matching_columns", "message", "condition"),
      list(message = paste0(
        term, ": uses the ", kept, " of ", supplied, " columns of the permutation ",
        "matrix that have the same units in the other arms as the observed assignment.\n"
      ), call = NULL)
    ))
  }
}
