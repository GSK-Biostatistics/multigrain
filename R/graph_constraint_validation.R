#' Validate a `multigrain_graph_constraint` object
#'
#' `validate_graph_constraint()` supports `graph_constraint()` to ensure its
#' output is always a valid object. It wraps the following functions:
#'   * `validate_hyp_constraint()`: ensures `hyp_constraint` is valid;
#'   * `validate_trans_constraint()`: checks the `trans_constraint` matrix;
#'   * `validate_gc_not_full()`: checks there are values to optimise (either in
#'   `hyp_constraint` or in`trans_constraint`)
#'
#' @param x (list) a list, containing 2 named elements `hyp_constraint` and
#'   `trans_constraint`. A precursor of a `multigrain_graph_constraint` object.
#'   Can also be a `multigrain_graph_constraint` object.
#' @param call The execution environment of a currently running function. Since
#'   this is a helper for `graph_constraint()` we don't want the errors to
#'   surface from `validate_trans_constraint()`, but rather from
#'   `graph_constraint()`. The corresponding function call is retrieved and
#'   mentioned in the error messages as the source of the error.
#'
#' @returns The input `x` unchanged.
#' @noRd
#'
#' @examples
#' gc <- graph_constraint_free(4)
#'
#' multigrain:::validate_graph_constraint(gc)
validate_graph_constraint <- function(
    x,
    verbose = "silent",
    call = rlang::caller_env()
) {
    verbose <- rlang::arg_match(verbose, values = verbosity_levels)

    hc_checks <- validate_hyp_constraint(x)
    tc_checks <- validate_trans_constraint(x)
    gc_checks <- validate_gc_not_full(x)

    status <- dplyr::bind_rows(
        hc_checks,
        tc_checks,
        gc_checks
    )

    attr(x, "validation_status") <- status

    valid_graph_constraint <- all_passed(status)
    attr(x, "valid") <- valid_graph_constraint

    if (verbose == "detail") {
        print(status)
    }

    if (!valid_graph_constraint) {
        # we always print the failing checks (unless they are already printed
        # due to verbose == "detail")
        if (verbose != "detail") {
            status |>
                dplyr::filter(!.data$passed) |>
                print()
        }

        cli::cli_abort(
            "The supplied {.arg hyp_constraint} and {.arg trans_constraint} \\
            do not build a valid graph constraint.",
            call = call
        )
    }

    x
}


#' Validate the hypothesis weight constraint vector
#'
#' `validate_hyp_constraint()` does not error, it collects the output of all
#' contained checks as a `tibble`.
#'
#' Wraps individual vector validation functions:
#'   * `validate_vec_na_num()`: ensures the vector does not have a single
#'   optimisable (i.e. `NA`) value;
#'   * `validate_vec_non_negative()`: checks individual values are greater than
#'   or equal to 0.
#'   * `validate_vec_upper_bound()`: checks individual values are less than or
#'   equal to than 1 (with tolerance).
#'   * `validate_vec_sum()`: checks the sum of the vector is 1 for _complete_
#'   vectors and less than 1 for _incomplete_ ones.
#'
#' @inheritParams validate_graph_constraint
#'
#' @returns The input `x` invisibly.
#' @noRd
validate_hyp_constraint <- function(x) {
    hc <- x$hyp_constraint
    arg_name <- "hyp_constraint"
    tolerance <- graph_constraint_get_tolerance(x)

    hc_na_num <- validate_vec_na_num(hc, arg_name = arg_name)
    hc_non_negative <- validate_vec_non_negative(hc, arg_name = arg_name)

    hc_upper_bound <- validate_vec_upper_bound(
        hc,
        arg_name = arg_name,
        tolerance = tolerance
    )

    hc_sum <- validate_vec_sum(
        hc,
        arg_name = arg_name,
        tolerance = tolerance
    )

    dplyr::bind_rows(
        hc_na_num,
        hc_non_negative,
        hc_upper_bound,
        hc_sum
    )
}

#' Validate the `trans_constraint` element of a `multigrain_graph_constraint`
#' object
#'
#' `validate_trans_constraint()` supports `validate_graph_constraint()` and
#' checks the `trans_constraint` matrix of `x`. It wraps:
#'   * `validate_matrix_square()`: checks the matrix is square.
#'   * `validate_matrix_diagonal()`: checks the diagonal values are `NA`.
#'   * `validate_matrix_dims()`: checks the matrix dimensions match `m`.
#'   * `validate_matrix_upper_bound()`: checks individual values are less
#'   than or equal to 1 (with tolerance).
#'   * `validate_matrix_non_negative()`: checks individual values are greater
#'   than or equal to 0.
#'   * `validate_matrix_row_sum()`: checks the sum of each row is 1 for
#'   _complete_ rows and less than 1 for _incomplete_ ones.
#'   * `validate_matrix_na_num()`: ensures each row does not have a single
#'   optimisable (i.e. `NA`) value.
#'
#' @inheritParams validate_graph_constraint
#'
#' @returns A tibble combining the results of the individual check functions,
#'   as produced by `dplyr::bind_rows()`.
#'
#' @noRd
validate_trans_constraint <- function(x) {
    tc <- x$trans_constraint
    arg_name <- "trans_constraint"

    tolerance <- graph_constraint_get_tolerance(x)
    m <- graph_constraint_get_m(x)

    tc_square <- validate_matrix_square(tc, arg_name = arg_name)
    tc_diagonal <- validate_matrix_diagonal(tc, arg_name = arg_name)
    tc_dims <- validate_matrix_dims(tc, m = m, arg_name = arg_name)
    tc_upper_bound <- validate_matrix_upper_bound(
        tc,
        tolerance = tolerance,
        arg_name = arg_name
    )
    tc_non_negative <- validate_matrix_non_negative(tc, arg_name = arg_name)
    tc_sum <- validate_matrix_row_sum(
        tc,
        tolerance = tolerance,
        arg_name = arg_name
    )
    tc_na_num <- validate_matrix_na_num(tc, arg_name = arg_name)

    dplyr::bind_rows(
        tc_square,
        tc_diagonal,
        tc_dims,
        tc_upper_bound,
        tc_non_negative,
        tc_sum,
        tc_na_num
    )
}

#' Validate that a `multigrain_graph_constraint` object is not full
#'
#' `validate_gc_not_full()` supports `validate_graph_constraint()` and checks
#' that `x` has at least one optimisable (i.e. `NA`) value, in either
#' `hyp_constraint` or `trans_constraint`. If `x` is "full" (i.e. has no `NA`
#' values in either element), there is nothing left to optimise.
#'
#' @inheritParams validate_graph_constraint
#'
#' @returns A single row tibble, as produced by `validation_status()`.
#'
#' @noRd
validate_gc_not_full <- function(x) {
    # TODO there is a bit of overlap in logic with `validate_matrix_complete()`
    # and `validate_vec_complete()`

    nas_in_hyp_constraint <- sum(is.na(x$hyp_constraint))
    nas_in_trans_constraint <- sum(is.na(x$trans_constraint))

    passed <- nas_in_hyp_constraint + nas_in_trans_constraint != 0

    msg_pass <- "There are hypothesis or transition weights to optimise."

    msg_fail <- "There are no hypothesis or transition weights to optimise."

    validation_status(
        check = "validate_gc_not_full",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}
