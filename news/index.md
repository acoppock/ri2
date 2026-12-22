# Changelog

## ri2 0.5.1

- Pairwise comparisons in multi-arm trials now condition on the other
  arms in the exact test too. When `sims` covered every possible
  assignment,
  [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  compared the observed estimate with assignments of all the arms, which
  puts units from the third arm into the comparison; with fewer `sims`
  it already re-randomized only the two arms. The p-value could
  therefore jump when `sims` reached the number of assignments: in a
  trial with two units in each of three arms, the upper-tailed p-value
  went from about 0.17 at `sims = 89` to 0.067 at `sims = 90`. Both now
  give 1/6. The same holds for a supplied `permutation_matrix`, or a
  declaration made from one: each comparison uses the columns with the
  same units in the other arms as the observed assignment, says how many
  there were, and stops if there are none. F-tests and test functions
  use every assignment, as before.
- Simulated p-values from a formula now draw from the design the
  declaration describes. When the units did not divide evenly among the
  arms of a multi-arm trial, some draws were assignments that the design
  cannot produce. Simple designs gave every unit the first unit’s
  probability, and simple designs with clusters assigned a fixed number
  of clusters. Draws under a given seed change for these designs, and
  for two-arm designs with a unit left over; when every count is a whole
  number they do not.
- [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  stops when a multi-arm declaration cannot produce the observed
  assignment, instead of computing a p-value from a design that was not
  used.
- `sims` now defaults to 999 instead of 1000, in
  [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  and [`ri_ci()`](https://alexandercoppock.com/ri2/reference/ri_ci.md).
  The observed assignment is itself a draw from the design, so 999
  simulations make 1,000 draws in all, and a test that rejects when p is
  at most 0.05 does so at most 5% of the time under the sharp null. With
  1,000 simulations the rate could reach 51/1001. Simulated p-values
  that relied on the default move by at most 0.001. A design with
  exactly 1,000 possible assignments is now simulated unless `sims` is
  at least 1000. The help page and vignette explain the choice, that a
  simulated p-value can be exactly zero, and what (H + 1)/(B + 1) does
  about it.
- Two-tailed p-values are correct when `sharp_hypothesis` gives each arm
  its own null. The values were recycled down the simulated estimates,
  so every arm was measured from every null in turn. F-tests under a
  nonzero `sharp_hypothesis` measured the F-statistic from the
  hypothesized effect; they now use the upper tail, as they already did
  under a null of zero.
- Exact p-values now weight each assignment by its probability. When
  `sims` is at least the number of possible assignments,
  [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  enumerates them all, and it averaged them equally even when the design
  does not make them equally likely, as when the number of units times
  `prob` is not a whole number, or under simple random assignment with
  `prob` other than 0.5. The error went in both directions: 0.029
  against a correct 0.066 for complete assignment of 6 units with
  `prob = 2.01/6`, and 0.25 against 0.04 for simple assignment with
  `prob = 0.2`. [`summary()`](https://rdrr.io/r/base/summary.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and
  [`ri_ci()`](https://alexandercoppock.com/ri2/reference/ri_ci.md) all
  use the weights. Designs whose assignments are equally likely, and
  p-values from simulated draws, are unchanged.
- p-values are no longer `NA` when some assignments give no estimate, as
  when simple random assignment puts every unit in one arm. Those
  assignments are left out, the p-value is computed from the rest, and
  [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  says how many there were. In multi-arm trials, an assignment with an
  empty baseline arm is now one of them: the regression had silently
  compared the remaining arms with each other instead.
- [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  warns when `permutation_matrix` lists every assignment of a
  declaration once and those assignments are not equally likely, since
  the columns of a supplied matrix get equal weight.
- [`ri_ci()`](https://alexandercoppock.com/ri2/reference/ri_ci.md)
  accepts a `permutation_matrix`. It had stopped because the argument
  was matched twice.
- Fixed
  [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  stopping with “subscript out of bounds” when the assignment column is
  logical (for example `Z <- conduct_ra(declaration) == 1`). A default
  two-arm declaration names its conditions 0 and 1, so the conditions
  FALSE and TRUE matched nothing in its probability table. A logical
  column is now treated as the 0/1 column it stands for whenever the
  declaration’s conditions are 0 and 1, for formulas, F-tests, and test
  functions alike.
- Fixed NA p-values in multi-arm trials when the assignment column is
  character rather than factor, which is what
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) produces.
  `conduct_conditional_ra()` assigned the factor that randomizr returns
  into a character vector, so the re-randomized units received level
  numbers (“1”, “2”) instead of condition names; and `conduct_ri_ATE()`
  rebuilt each pairwise comparison’s design matrix from a factor with
  only the two compared levels, so one column was recycled into two and
  every simulated estimate was NA. The conditional draw now keeps every
  observed condition as a level and returns character when given
  character, and the per-draw factor carries the full set of condition
  names. Found through the EGAP methods guide on ri2, whose three-arm
  example had printed NA since 2023 (egap/methods-guides#48;
  [@jwbowers](https://github.com/jwbowers),
  [\#42](https://github.com/acoppock/ri2/issues/42)).
- Fixed a silent failure with custom declarations.
  [`obtain_num_permutations()`](https://declaredesign.org/r/randomizr/reference/obtain_num_permutations.html)
  on a declaration made from a `permutation_matrix` is the width of that
  matrix, so a matrix with more columns than `sims` skipped the
  exact-test branch and fell through to the conditional re-randomization
  path, which has no method for that class. Every draw came back as the
  observed assignment, giving a null distribution with a single value
  and a p-value of 1 whatever the data. A custom declaration’s
  permutation matrix is the complete reference set, so it is now always
  used, however `sims` compares to its width.
- `conduct_conditional_ra()` now errors on a declaration class it does
  not handle. Its branches were a chain of `if` statements with no
  `else`, over a variable initialized to the observed assignment, so any
  unrecognized class returned the observed assignment for every draw
  rather than raising anything. That is the mechanism behind the bug
  above, and it would have silently repeated for any design type added
  to randomizr in future.

## ri2 0.5.0

CRAN release: 2026-07-29

- Fixed wrong null distributions when the assignment variable appears in
  more than one term of the formula, such as `Y ~ Z * X`. Only the
  assignment columns of the design matrix were updated for each
  permutation, so interaction columns kept their observed values and the
  design matrix disagreed with itself about what the assignment was. The
  resulting null distribution was too narrow and p-values were
  anti-conservative. Such formulas now rebuild the design matrix from
  the permuted assignment; the single-term case keeps the faster
  column-patching path.
- Added a `potential_outcomes` argument to
  [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  ([\#19](https://github.com/acoppock/ri2/issues/19)). Naming one column
  of `data` per treatment condition states the sharp hypothesis as a
  full schedule of potential outcomes, which allows hypothesized effects
  that vary across units; `sharp_hypothesis` can only express a constant
  shift per arm. Build the columns however you like, holding each unit’s
  observed outcome fixed for the condition it was assigned to. Supplied
  columns are checked against the observed outcomes, which catches
  columns given in the wrong order and schedules that do not preserve
  what was observed.
- Supplying a non-zero `sharp_hypothesis` to
  [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  alongside `test_function` without also naming `outcome` is now an
  error. `outcome` defaults to `NULL`, in which case the switching
  equation never ran and the hypothesis was silently ignored.
- [`conduct_ri()`](https://alexandercoppock.com/ri2/reference/conduct_ri.md)
  now errors when the assignment variable does not appear in the
  formula, or in either model of a nested-model comparison. Only the
  assignment column is permuted, so columns derived from it are never
  recomputed; previously such a call ran and returned a degenerate null
  distribution with a p-value of 1 regardless of the data.
- Supplying `sampling_weights` alongside `test_function` is now an error
  rather than being silently ignored. ri2 cannot weight an arbitrary
  scalar statistic, so weighting belongs inside the test function; the
  error message says how.
- Vignette gains a “Factorial designs” section
  ([\#27](https://github.com/acoppock/ri2/issues/27)) showing that a
  factorial is a multi-arm trial over its cells, and how to test any
  factorial estimand by deriving the factors inside a `test_function`.
- Fixed multi-arm trial bug
  ([\#33](https://github.com/acoppock/ri2/issues/33)): arms 2+ now each
  get a fresh conditional permutation matrix instead of reusing the
  first arm’s matrix, giving correct p-values for all arms.
- Fixed silent outcome transformation dropping
  ([\#20](https://github.com/acoppock/ri2/issues/20)): `log(Y) ~ Z` and
  other formula transformations now apply correctly via
  [`model.frame()`](https://rdrr.io/r/stats/model.frame.html).
- Fixed S3 class name conflict with `bit::ri`
  ([\#28](https://github.com/acoppock/ri2/issues/28)): class is now
  `"ri2"`.
- Fixed histogram bar stacking
  ([\#6](https://github.com/acoppock/ri2/issues/6)): use `fill`
  aesthetic instead of `alpha` in `plot.ri2()`.
- Fixed [`plot()`](https://rdrr.io/r/graphics/plot.default.html) failing
  to draw any bars when the number of simulations is not a multiple of
  20 ([\#32](https://github.com/acoppock/ri2/issues/32), thanks
  [@mreece13](https://github.com/mreece13)): the bin count is now
  floored to a whole number, as
  [`geom_histogram()`](https://ggplot2.tidyverse.org/reference/geom_histogram.html)
  requires.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) no longer
  over-bins multi-arm results. The bin count came from the total number
  of simulated estimates, but the plot facets by term, so a four-arm
  trial drew three times as many bins per panel as a two-arm trial over
  the same number of simulations per panel. Bins are now chosen per
  panel.
- Replaced floating-point rounding hack with tolerance-based comparison
  in `summary.ri2()` and `plot.ri2()`.
- Implemented `sampling_weights` argument
  ([\#16](https://github.com/acoppock/ri2/issues/16)): pass a column
  name containing sampling weights; multiplied with the auto-computed
  IPW weights when both are present.
- Removed `IPW_weights` argument: pre-specified IPW weights are
  incoherent for RI because weights must vary with each permuted
  assignment. IPW is always computed from the declaration via
  [`obtain_condition_probabilities()`](https://declaredesign.org/r/randomizr/reference/obtain_condition_probabilities.html).
- Implemented clustered standard errors for `studentize = TRUE`: add a
  `clusters` argument; CR2 SEs are used automatically when clusters are
  supplied.
- Added [`ri_ci()`](https://alexandercoppock.com/ri2/reference/ri_ci.md)
  for randomization inference confidence intervals by test inversion
  ([\#31](https://github.com/acoppock/ri2/issues/31)).
- Added explicit NA checks with informative messages
  ([\#2](https://github.com/acoppock/ri2/issues/2)).
- Moved `randomizr` and `estimatr` from `Depends` to `Imports`. To keep
  [`library(ri2)`](https://alexandercoppock.com/ri2/) self-sufficient,
  [`declare_ra()`](https://declaredesign.org/r/randomizr/reference/declare_ra.html),
  [`conduct_ra()`](https://declaredesign.org/r/randomizr/reference/conduct_ra.html),
  the `*_ra()` assignment functions, and the `obtain_*()` helpers are
  now re-exported from ri2, so existing scripts that relied on
  `randomizr` being attached continue to work.

## ri2 0.4.1

CRAN release: 2025-10-14

- Minor patch release fixing package documentation and link anchors.

## ri2 0.4.0

CRAN release: 2022-05-26

- disabled tests that check against the `ri` package because it is no
  longer on CRAN.

## ri2 0.2.0

CRAN release: 2020-12-07

- added support for user-supplied permutation matrix
- fixed a non-zero null bug
- Added a `NEWS.md` file to track changes to the package.
