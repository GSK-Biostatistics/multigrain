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

is `trans_matrix` a matrix;

is `trans_matrix` square;

diagonal of the `trans_matrix` is 0;

all `trans_matrix` elements are greater than or equal to 0;

all `trans_matrix` elements are less than or equal to 1;

\[\] `trans_matrix` rows sum to 1

\[\] does `hyp_weight` length matches the dimensions of the matrix
(`m`?);

all `hyp_weight` elements are greater than or equal to 0;

all `hyp_weight` elements are less than or equal to 1;

\[\] `hyp_weight` sums to 1;
