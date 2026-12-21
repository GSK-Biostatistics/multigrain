# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)

# TODO document replacements:
# * `diagnose_trans_constr_gt1()` -> `validate_matrix_upper_bound()`
# * `assert_trans_constr_gt1()` -> `validate_matrix_upper_bound()`
# * `assert_trans_constr_row_sums()` -> `validate_matrix_row_sum()`:
# * `diagnose_trans_constr_row_sums()` -> `validate_matrix_row_sum()`
# * `assert_trans_constr_row_na()` -> `validate_matrix_na_num()`
# * `diagnose_trans_constr_row_na()` -> `validate_matrix_na_num()`
#
# * a combination of upper bound and non-negative replaces:
#     * `assert_trans_constr_values()`
