# NA

Graph validation checklist (delete before merging):

returns `TRUE` or `FALSE`

warns if `FALSE`

does not error

gates and error in
[`calc_power_pvals()`](https://gsk-biostatistics.github.io/multigrain/dev/reference/calc_power_pvals.md)

`ga_valid` and `local_valid`

takes `tolerance`, but it is never actually called with a user-supplied
tolerance, nor is it extracted from a another object (such as a
`graph_constraint`)

the checks are:

all `hyp_weight` elements are greater than or equal to 0;

all `hyp_weight` elements are less than or equal to 1;

`hyp_weight` sums to 1;

is `trans_matrix` a matrix;

is `trans_matrix` square;

do the `trans_matrix` dimension match `hyp_weight` length (`m`?);

diagonal of the `trans_matrix` is 0;

all `trans_matrix` elements are greater than or equal to 0;

all `trans_matrix` elements are less than or equal to 1;

`trans_matrix` rows sum to 1

still TODO:

- review the cli messaging. Should we refer to it as `trans_matrix` or
  should we call it `transition matrix`. In the past we used
  `transition matrix` and `transition matrix constraint` to refer to
  `trans_constraint` - we should probably revisit those and make them
  all `transition matrix constraint`.
- names = transition matrix / transition weight constraint matrix

can we end up with contradictions in tolerance?

## Phase 1

- `multigrain_graph` class - not exported
- `tolerance`: inherited and used in all comparisons to 1
- `sum_to_one_constraint`: only applies to transition matrices
- terminology: “transition matrix” and “transition weight constraint
  matrix”

## Phase 2

- replicate the validation approach taken with `multigrain_graph` with
  `graph_constraint`

## Phase 3

- decide if we want users to supply a `multigrain_graph` to
  `calc_power_pvals` (!!! breaking change)
