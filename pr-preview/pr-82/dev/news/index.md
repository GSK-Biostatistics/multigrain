# Changelog

## multigrain (development version)

### New functionality

- New
  [`family_spec()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/family_spec.md)
  and `families` argument of
  [`graph_optimise()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_optimisation.md)
  and
  [`calc_power_pvals()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/calc_power_pvals.md):
  optimise graphs whose nodes are families of hypotheses (Maurer and
  Bretz, 2014). Hypotheses within a family are tested with Hommel’s,
  Hochberg’s, Holm’s, or fixed-sequence procedures, and a family passes
  its weight on only when all of its hypotheses are rejected. With
  `families`,
  [`calc_power_pvals()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/calc_power_pvals.md)
  also returns `family_power`. See the new article “Families of
  hypotheses”.

### Changes

- [`calc_power_pvals()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/calc_power_pvals.md)
  and
  [`graph_optimise()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_optimisation.md)
  now error if `pvals` contains `NA`, `NaN`, infinite, or out-of-range
  (`< 0` or `> 1`) values. Previously, `NA` p-values were silently never
  rejected when `families = NULL`.
- Renamed the `multigrain_verbosity`option to `multigrain.verbosity`.
  The retrieval function
  ([`multigrain_verbosity()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/multigrain_verbosity.md))
  remains unchanged.

### Minor improvements and bug fixes

- Fixed a bug where passing `names = "auto"` explicitly to
  [`graph_constraint_free()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_constraint_free.md)
  or
  [`graph_constraint()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_constraint.md)
  failed with a length error.
- The global search in
  [`graph_optimise()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_optimisation.md)
  now uses a “split-merge” mutation instead of the per-parameter
  truncated Cauchy mutation. Each mutation works on one decoded weight
  vector or transition row: it either merges two edges (the smaller
  gives its weight to the larger) or moves weight between two edges by a
  reflected Cauchy step. The default global search disables crossover
  (`pcrossover = 0`) and mutates every individual (`pmutation = 1`).
- [`calc_power_pvals()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/calc_power_pvals.md)
  now validates `hyp_weight` and `trans_matrix` with an optional
  `tolerance` (similar to
  [`is_graph_valid()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/is_graph_valid.md)).
- [`is_graph_valid()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/is_graph_valid.md)
  now prints a detailed, per-check breakdown of why a graph is invalid
  (rather than a single warning), and errors (rather than warning and
  returning `FALSE`) when `hyp_weight` is not numeric or `trans_matrix`
  is not a numeric matrix.
- `tolerance` is applied only to the upper-bound checks (`hyp_weight`/
  `trans_matrix` values compared to `1`), not to the lower-bound checks
  (values compared to `0`), since negative values are never valid and
  there is no equivalent floating-point “expected equality” to be
  tolerant of.
- The graphical shortcut used to score candidate graphs (in
  [`graph_optimise()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_optimisation.md),
  [`calc_power_pvals()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/calc_power_pvals.md)
  and pruning) now pre-computes the local critical values for every
  intersection once per graph and looks them up in each simulated trial,
  instead of updating the graph after every rejection. This is faster
  for small and moderate numbers of hypotheses and gives the same
  rejections; the previous algorithm is still used for large numbers of
  hypotheses. There is no user-visible API change. The approach follows
  `graph_test_shortcut_fast()` in the graphicalMCP package (Xi and
  Brockmann, 2024).
- When `graph_constraint(..., diagnose = TRUE)` encounters an invalid
  constraint, the resulting error message no longer includes the
  suggestion to re-run with `diagnose = TRUE`, since that mode is
  already active.
- Fixed a bug in `check_equal()` that was affecting equality checks with
  tolerance for vectors of length \> 1.
  ([\#64](https://github.com/GSK-Biostatistics/multigrain/issues/64),
  [@dragosmg](https://github.com/dragosmg))

## multigrain 1.0.0

CRAN release: 2026-10-18

- Initial release.
- Added a NEWS.md file to track package changes.
