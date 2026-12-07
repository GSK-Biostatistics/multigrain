# multigrain (development version)

* New `family_spec()` and `families` argument of `graph_optimise()` and
  `calc_power_pvals()`: optimise graphs whose nodes are families of hypotheses
  (Maurer and Bretz, 2014). Hypotheses within a family are tested with
  Hommel's, Hochberg's or Holm's procedure, and a family passes its weight on
  only when all of its hypotheses are rejected. With `families`,
  `calc_power_pvals()` also returns `family_power`. See the new article
  "Families of hypotheses".
* `family_spec()` gains `"fixed-sequence"` as a within-family test:
  hypotheses are tested, in the order supplied in `members`, against the
  family's local significance level, stopping at the first non-rejection;
  p-values are not adjusted, and the family passes its weight on only when
  every member is rejected.

# multigrain 1.0.0

* Initial release.
* Added a NEWS.md file to track package changes.
