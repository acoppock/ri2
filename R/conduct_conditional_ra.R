# Re-randomize the units in two conditions as the declaration would, given that
# every other unit keeps its observed condition.
conduct_conditional_ra <- function(declaration, assignment_vec, conditions) {
  conditional_ra(declaration, assignment_vec, conditions)()
}

# The function that makes one such draw. The design is worked out once, here.
conditional_ra <-
  function(declaration, assignment_vec, conditions) {

    # Checks

    if (length(conditions) != 2) {
      stop("conditions must be of length 2.")
    }

    if (!all(conditions %in% assignment_vec)) {
      stop(
        "Both condition names supplied to the conditions argument must be present in the assigment vector supplied to assignment_vec."
      )
    }

    # Every branch below is an `if` with no `else`, and assignment_vec_new starts
    # as the observed assignment, so an unrecognised declaration class used to
    # fall through and return the observed assignment for every draw. That gives
    # a null distribution with one unique value and a p-value of 1 whatever the
    # data, with no error. Fail loudly instead.
    known <- c("ra_simple", "ra_complete", "ra_blocked", "ra_clustered",
               "ra_blocked_and_clustered")
    if (!inherits(declaration, known)) {
      stop(
        "Conditional random assignment is not implemented for a declaration of class ",
        paste(setdiff(class(declaration), "ra_declaration"), collapse = "/"),
        ".\nSupply `permutation_matrix` to conduct_ri() directly, or use a ",
        "declaration from declare_ra() of one of these kinds: ",
        paste(sub("^ra_", "", known), collapse = ", "), ".",
        call. = FALSE
      )
    }

    in_pair <- assignment_vec %in% conditions
    clusters <- declaration$clusters
    ids <- if (is.null(clusters)) seq_along(assignment_vec) else match(clusters, unique(clusters))
    first <- which(!duplicated(ids))
    probs <- declaration$probabilities_matrix[first, , drop = FALSE]
    pair <- match(paste0("prob_", conditions), colnames(probs))
    if (anyNA(pair)) {
      stop("The declaration has no condition named ",
           paste(conditions[is.na(pair)], collapse = " or "), ".", call. = FALSE)
    }

    simple <- inherits(declaration, "ra_simple") || isTRUE(declaration$simple)
    if (simple) {
      drawn <- which(in_pair[first])
      chance <- probs[drawn, pair[2]] / rowSums(probs[drawn, pair, drop = FALSE])
    } else {
      observed <- match(paste0("prob_", assignment_vec[first]), colnames(probs))
      blocks <- if (is.null(declaration$blocks)) rep(1, length(first)) else declaration$blocks[first]
      by_block <- lapply(split(seq_along(first), blocks), function(rows) {
        count <- conditional_count(
          expected = length(rows) * probs[rows[1], ],
          observed = tabulate(observed[rows], ncol(probs)),
          pair = pair
        )
        c(list(drawn = rows[in_pair[first][rows]]), count)
      })
    }

    function() {
      second <- rep(NA, length(first))
      if (simple) {
        second[drawn] <- stats::runif(length(drawn)) > 1 - chance
      } else {
        for (block in by_block) {
          n_second <- block$at_least
          if (block$chance > 0) n_second <- n_second + (stats::runif(1) > 1 - block$chance)
          labels <- rep(c(FALSE, TRUE), c(length(block$drawn) - n_second, n_second))
          second[block$drawn] <- labels[sample.int(length(labels))]
        }
      }
      assignment_vec_new <- assignment_vec
      assignment_vec_new[in_pair] <- conditions[second[ids[in_pair]] + 1]
      assignment_vec_new
    }
  }

# How many of a block's units in the two arms of `pair` go to the second under the
# design, given the counts observed in the other arms: at least `at_least`, and one
# more with probability `chance`. Each arm gets the whole part of its expected
# count, and the units left over go to arms at random, at most one to each.
conditional_count <- function(expected, observed, pair) {
  whole <- floor(expected + 1e-8)
  extra <- expected - whole
  extra[extra < 1e-8] <- 0
  left_over <- sum(observed[pair]) - sum(whole[pair])
  above <- observed - whole
  if (left_over < 0 || left_over > sum(extra[pair] > 0) ||
      any(above[-pair] < 0 | above[-pair] > (extra[-pair] > 0))) {
    stop("The declaration cannot produce the observed assignment: the number of ",
         "units in each condition does not match the design.", call. = FALSE)
  }
  if (left_over != 1) {
    return(list(at_least = whole[pair[2]] + (left_over == 2), chance = 0))
  }

  others <- setdiff(which(above > 0), pair)
  chance <- if (length(others) == 0) {
    extra[pair]
  } else {
    vapply(pair, function(arm) chance_left_over(extra, c(others, arm)), numeric(1))
  }
  list(at_least = whole[pair[2]], chance = chance[2] / sum(chance))
}

# Probability that the units left over go to exactly the arms in `arms`.
# randomizr lists it as a design with one unit for each of them.
chance_left_over <- function(extra, arms) {
  arms <- sort(arms)
  small <- randomizr::declare_ra(
    N = length(arms),
    prob_each = extra / length(arms),
    conditions = seq_along(extra)
  )
  assigned <- randomizr::obtain_permutation_matrix(small)
  same <- apply(assigned, 2, function(z) identical(sort(as.integer(z)), as.integer(arms)))
  sum(randomizr::obtain_permutation_probabilities(small)[same])
}

# Columns of `assignments` with the same units as `assignment_vec` in every arm
# outside the pair. A unit may not enter those arms any more than leave them.
same_other_arms <- function(assignments, assignment_vec, conditions) {
  arm <- function(z) {
    if (is.logical(z)) z[] <- as.integer(z)
    z <- as.character(z)
    z[z %in% as.character(conditions)] <- NA
    match(z, unique(as.character(assignment_vec)), nomatch = 0L, incomparables = NA)
  }
  observed <- arm(assignment_vec)
  which(colSums(matrix(arm(assignments), nrow(assignments)) != observed) == 0)
}
