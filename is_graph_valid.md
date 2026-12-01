Graph validation checklist (delete before merging):


* still TODO:
    * review the cli messaging. Should we refer to it as `trans_matrix` or should we call it `transition matrix`. In the past we used `transition matrix` and `transition matrix constraint` to refer to `trans_constraint` - we should probably revisit those and make them all `transition matrix constraint`.
    * names = transition matrix / transition weight constraint matrix

## Phase 1

* terminology: "transition matrix" and "transition weight constraint matrix"


## Phase 2

* replicate the validation approach taken with `multigrain_graph` with `graph_constraint`

## Phase 3

* decide if we want users to supply a `multigrain_graph` to `calc_power_pvals` (!!! breaking change)
