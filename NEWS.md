# multigrain (development version)

## New functionality

* New `family_spec()` and `families` argument of `graph_optimise()` and
  `calc_power_pvals()`: optimise graphs whose nodes are families of hypotheses
  (Maurer and Bretz, 2014). Hypotheses within a family are tested with
  Hommel's, Hochberg's, Holm's, or fixed-sequence procedures, and a family
  passes its weight on only when all of its hypotheses are rejected. With
  `families`, `calc_power_pvals()` also returns `family_power`. See the new
  article "Families of hypotheses".

## Minor improvements and bug fixes

* The global search in `graph_optimise()` now uses a "split-merge" mutation
  instead of the per-parameter truncated Cauchy mutation. Each mutation works
  on one decoded weight vector or transition row: it either merges two edges
  (the smaller gives its weight to the larger) or moves weight between two edges
  by a reflected Cauchy step. The default global search disables crossover
  (`pcrossover = 0`) and mutates every individual (`pmutation = 1`).

* The graphical shortcut used to score candidate graphs (in `graph_optimise()`,
  `calc_power_pvals()` and pruning) now pre-computes the local critical values
  for every intersection once per graph and looks them up in each simulated
  trial, instead of updating the graph after every rejection. This is faster
  for small and moderate numbers of hypotheses and gives the same rejections;
  the previous algorithm is still used for large numbers of hypotheses. There
  is no user-visible API change. The approach follows
  `graph_test_shortcut_fast()` in the graphicalMCP package (Xi and Brockmann,
  2024).

# multigrain 1.0.0

* Initial release.
* Added a NEWS.md file to track package changes.
