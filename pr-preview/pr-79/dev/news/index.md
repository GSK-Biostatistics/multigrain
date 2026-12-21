# Changelog

## multigrain (development version)

### New functionality

### Changes

- Renamed the `multigrain_verbosity`option to `multigrain.verbosity`.
  The retrieval function
  ([`multigrain_verbosity()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/multigrain_verbosity.md))
  remains unchanged.
- The `diagnose` argument of
  [`graph_constraint()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_constraint.md)
  is deprecated and no longer has any effect; supplying it now issues a
  warning.
- [`graph_constraint()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/graph_constraint.md)
  gains a `verbose` argument, forwarded to its internal validation,
  controlling how much detail is printed about individual constraint
  checks (`"info"`, `"detail"`, or `"silent"`); see
  [`multigrain_verbosity()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/multigrain_verbosity.md).

### Minor improvements and bug fixes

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
