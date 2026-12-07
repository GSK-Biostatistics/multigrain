#' Validate a `multigrain_graph_constraint` object
#'
#' `validate_graph_constraint()` supports `graph_constraint()` to ensure its
#' output is always a valid object. It wraps the following functions:
#'   * diagnosis functions: optional, they inform both on success and failure:
#'      * `diagnose_graph_constraint_not_full()`: checks there are values to
#'      optimise (either in `hyp_constraint` or in `trans_constraint`).
#'      * `diagnose_trans_constr()`: wraps:
#'        * `diagnose_trans_constr_gt1()`: informs on values greater than 1.
#'        * `diagnose_trans_constr_lt0()`: informs on values less than 0.
#'        * `diagnose_trans_constr_row_na()`: informs on the number of `NA`s.
#'        * `diagnose_trans_constr_row_sums()`: informs on row sums.
#'   * assertion functions: they error when condition is not met:
#'     * `assert_graph_constraint_not_full()`: asserts there are values to
#'     optimise (neither `hyp_constraint` or `trans_constraint` are "full").
#'     * `assert_trans_constr()`: wraps
#'       * `assert_trans_constr_values()`: asserts the values are between 0 and
#'       1.
#'       * `assert_trans_constr_row_na()`: asserts the rows do not have a single
#'       optimisable (i.e. `NA`) value.
#'       * `assert_trans_constr_row_sums()`: asserts the sum of the rows is not
#'       greater than 1.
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

    status <- dplyr::bind_rows(
        hc_checks,
        tc_checks
    )

    attr(x, "validation_status") <- status

    valid_graph_constraint <- all(status$passed)
    attr(x, "valid") <- valid_graph_constraint

    if (verbose == "detail") {
        print_validation_status(status)
    }

    if (!valid_graph_constraint) {
        failed_messages <- status |>
            dplyr::filter(!.data$passed) |>
            dplyr::pull(message)

        cli::cli_abort(
            c(
                "The supplied {.arg hyp_constraint} and \\
                {.arg trans_constraint} do not build a valid graph constraint.",
                rlang::set_names(failed_messages, "x")
            ),
            call = call
        )
    }

    # assert_graph_constraint_not_full(x, diagnose = diagnose, call = call)
    # assert_trans_constr(x, diagnose = diagnose, call = call)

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
#'   * `validate_vec_lt0()`: checks individual values are greater than or equal
#'   to 0.
#'   * `validate_vec_gt1()`: checks individual values are less than or equal
#'   to than 1 (with tolerance).
#'   * `validate_vec_complete_sum()`: checks the sum of the vector is 1 for
#'   _complete_ vectors.
#'   * `validate_vec_incomplete_sum()`: checks the sum of the vector is less
#'   than 1 for _incomplete_ vectors.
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
    hc_lt0 <- validate_vec_lt0(hc, arg_name = arg_name)

    hc_gt1 <- validate_vec_gt1(
        hc,
        arg_name = arg_name,
        tolerance = tolerance
    )

    if (vec_is_complete(hc)) {
        hc_sum <- validate_vec_complete_sum(
            hc,
            arg_name = arg_name,
            tolerance = tolerance
        )
    } else {
        hc_sum <- validate_vec_incomplete_sum(
            hc,
            arg_name = arg_name,
            tolerance = tolerance
        )
    }

    dplyr::bind_rows(
        hc_na_num,
        hc_lt0,
        hc_gt1,
        hc_sum
    )
}

validate_trans_constraint <- function(x) {
    tc <- x$trans_constraint
    arg_name <- "trans_constraint"

    tolerance <- graph_constraint_get_tolerance(x)
    m <- graph_constraint_get_m(x)

    tc_square <- validate_matrix_square(tc)
    tc_diagonal <- validate_matrix_diagonal(tc)
    tc_dims <- validate_matrix_dims(tc, m = m)
    tc_gt1 <- validate_matrix_gt1(tc, tolerance = tolerance)
    tc_lt0 <- validate_matrix_lt0(tc)

    dplyr::bind_rows(
        tc_square,
        tc_diagonal,
        tc_dims,
        tc_gt1,
        tc_lt0
    )
}


# nolint start: object_length_linter
assert_graph_constraint_not_full <- function(
    x,
    diagnose = FALSE,
    call = rlang::caller_env()
) {
    # nolint end
    nas_in_hyp_constraint <- sum(is.na(x$hyp_constraint))
    nas_in_trans_constraint <- sum(is.na(x$trans_constraint))

    if (nas_in_hyp_constraint + nas_in_trans_constraint == 0) {
        cli::cli_abort(
            c(
                "No hypothesis or transition weights to optimise.",
                i = inform_diagnose(diagnose)
            ),
            call = call
        )
    }

    invisible(x)
}

# nolint start: object_length_linter
diagnose_graph_constraint_not_full <- function(x) {
    # nolint end
    nas_in_hyp_constraint <- sum(is.na(x$hyp_constraint))
    nas_in_trans_constraint <- sum(is.na(x$trans_constraint))

    if (nas_in_hyp_constraint + nas_in_trans_constraint == 0) {
        cli::cli_alert_danger(
            "The {.code multigrain_graph_constraint} object is \\
            {.emph complete}. There are no hypothesis or transition weights \\
            to optimise."
        )
    }

    invisible(x)
}
