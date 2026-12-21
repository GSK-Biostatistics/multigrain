#' Generic matrix validation functions
#'
#' A family of validators for a numeric matrix (e.g. `trans_constraint` or
#' `trans_matrix`), returning a `validation_status` tibble. Most validators
#' return a 1-row tibble, with `validate_matrix_row_sum()` being the exception
#' (as it returns a tibble with one row per matrix row + an aggregation row per
#' check type - complete or incomplete row sum check):
#'   * `validate_matrix_square()`: checks the matrix is square.
#'   * `validate_matrix_dims()`: checks the matrix has the expected dimensions.
#'   * `validate_matrix_diagonal()`: checks all values on the matrix diagonal
#'   are 0.
#'   * `validate_matrix_complete()`: checks the matrix does not contain any
#'   missing values.
#'   * `validate_matrix_upper_bound()`: checks no value exceeds an
#'   `upper_bound_value`, within `tolerance`.
#'   * `validate_matrix_non_negative()`: checks all values are greater than or
#'   equal to `0`.
#'   * `validate_matrix_row_sum()`: checks the row sums are 1, within tolerance,
#'   for complete rows, and less than 1 for incomplete ones.
#'   * `validate_matrix_na_num()`: checks each row does not have a single
#'   optimisable (i.e. `NA`) value.
#'
#' @param x A numeric matrix.
#' @param arg_name The name of the argument being validated, used in the
#'   returned message.
#'
#' @returns A tibble with `check`, `passed`, and `message` columns.
#' @name validate_matrix
#' @noRd
#' @include validate_vec.R
NULL

# Matrix is square  ------------------------------------------------------

validate_matrix_square <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- dim(x)[1] == dim(x)[2]

    msg_pass <- cli::format_inline("{.arg {arg_name}} is a square matrix.")

    msg_fail <- cli::format_inline("{.arg {arg_name}} is not a square matrix.")

    validation_status(
        check = "validate_square",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}

# Matrix dimensions are consistent with m --------------------------------

validate_matrix_dims <- function(
    x,
    m,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)
    matrix_dims <- dim(x)
    passed <- matrix_dims[1] == m && matrix_dims[2] == m

    msg_pass <- cli::format_inline(
        "{.arg {arg_name}} has {.field {m}} rows and {.field {m}} columns."
    )

    msg_fail <- cli::format_inline(
        c(
            "{.arg {arg_name}} must have {.field {m}} rows and {.field {m}} ",
            "columns. It has {cli::col_red(matrix_dims[1])} rows and ",
            "{cli::col_red(matrix_dims[2])} columns."
        )
    )

    validation_status(
        check = "validate_dims",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}

# Matrix diagonal is all 0s ----------------------------------------------

validate_matrix_diagonal <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)

    diagonal <- diag(x)
    passed <- all(diagonal == 0, na.rm = TRUE) && !anyNA(diagonal)

    msg_pass <- cli::format_inline(
        "All values on the {.arg {arg_name}} diagonal are {.field 0}."
    )

    msg_fail <- cli::format_inline(
        c(
            "One or more values on the {.arg {arg_name}} diagonal are not ",
            "{.field 0}."
        )
    )

    validation_status(
        check = "validate_diagonal",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Matrix is complete -----------------------------------------------------

validate_matrix_complete <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)

    row_sums <- rowSums(x)
    passed <- !anyNA(row_sums)

    msg_pass <- cli::format_inline(
        "No {.arg {arg_name}} rows contain missing values."
    )

    msg_fail <- cli::format_inline(
        "One or more {.arg {arg_name}} rows contain missing values."
    )

    validation_status(
        check = "validate_complete",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Matrix values are not greater than 1 -----------------------------------

#' Combine row-level and aggregated upper-bound check results
#'
#' Composes the pass/fail summary message, aggregates the row-level results
#' into a single summary row (via `summarise_check_results()`), then appends
#' it to the row-level results, ordering rows so that the summary row appears
#' first, followed by its individual row-level results in row-number order.
#'
#' @param results_df A data frame with `check` (character) and `passed`
#'   (logical) columns, as returned by `validate_vec_upper_bound()`.
#' @param arg_name The name of the argument being validated, used in the
#'   summary message.
#' @param upper_bound_value The value values are being compared against,
#'   used in the summary message. Defaults to `1`.
#'
#' @return A `tibble` with `check`, `passed`, and `message` columns,
#'   containing both the original row-level results and the aggregated
#'   summary row, ordered with the summary row first.
#'
#' @noRd
process_upper_bound_results <- function(
    results_df,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    upper_bound_value = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    msg_pass <- cli::format_inline(
        c(
            "All {.arg {arg_name}} rows have values less than or equal to ",
            "{.field {upper_bound_value}}."
        )
    )

    msg_fail <- cli::format_inline(
        c(
            "One or more {.arg {arg_name}} rows have values greater than ",
            "{.field {upper_bound_value}}."
        )
    )

    agg_check_results_df <- summarise_check_results(
        results_df,
        msg_pass = msg_pass,
        msg_fail = msg_fail
    )

    combine_check_results(results_df, agg_check_results_df)
}

validate_matrix_upper_bound <- function(
    x,
    upper_bound_value = 1,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)
    matrix_rows <- pull_rows(x)

    check_results_df <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            validate_vec_upper_bound(
                x,
                upper_bound_value = upper_bound_value,
                arg_name = arg_name,
                tolerance = tolerance,
                row_num = idx
            )
        }
    ) |>
        dplyr::bind_rows(.id = "id")

    process_upper_bound_results(
        check_results_df,
        upper_bound_value = upper_bound_value,
        arg_name = arg_name
    )
}
# Matrix values are not less than 0 --------------------------------------

#' Combine row-level and aggregated non-negative check results
#'
#' Composes the pass/fail summary message, aggregates the row-level results
#' into a single summary row (via `summarise_check_results()`), then appends
#' it to the row-level results, ordering rows so that the summary row appears
#' first, followed by its individual row-level results in row-number order.
#'
#' @param results_df A data frame with `check` (character) and `passed`
#'   (logical) columns, as returned by `validate_vec_non_negative()`.
#' @param arg_name The name of the argument being validated, used in the
#'   summary message.
#'
#' @return A `tibble` with `check`, `passed`, and `message` columns,
#'   containing both the original row-level results and the aggregated
#'   summary row, ordered with the summary row first.
#'
#' @noRd
process_non_negative_results <- function(
    results_df,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    )
) {
    arg_name <- rlang::arg_match(arg_name)

    msg_pass <- cli::format_inline(
        c(
            "All {.arg {arg_name}} rows have values greater than or equal to ",
            "{.field 0}."
        )
    )

    msg_fail <- cli::format_inline(
        "One or more {.arg {arg_name}} rows have negative values."
    )

    agg_check_results_df <- summarise_check_results(
        results_df,
        msg_pass = msg_pass,
        msg_fail = msg_fail
    )

    combine_check_results(results_df, agg_check_results_df)
}

validate_matrix_non_negative <- function(
    x,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    )
) {
    arg_name <- rlang::arg_match(arg_name)
    matrix_rows <- pull_rows(x)

    check_results_df <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            validate_vec_non_negative(
                x,
                arg_name = arg_name,
                row_num = idx
            )
        }
    ) |>
        dplyr::bind_rows(.id = "id")

    process_non_negative_results(
        check_results_df,
        arg_name = arg_name
    )
}


# Matrix row sums -------------------------------------------------------

#' Combine row-level and aggregated row-sum check results
#'
#' Composes the pass/fail summary message for each `check` present in
#' `results_df` (complete vs incomplete row sum, as applicable), aggregates
#' the row-level results into one summary row per check (via
#' `summarise_check_results()`, called once per check group), then appends
#' them to the row-level results, ordering rows so that each check's summary
#' row appears immediately before its individual row-level results, sorted
#' by row number.
#'
#' @param results_df A data frame with `check` (character) and `passed`
#'   (logical) columns, such as the one returned by row-sum validation
#'   checks (e.g. containing a `"validate_complete_sum"` check).
#' @param arg_name The name of the argument being validated, used in the
#'   summary message.
#' @param compare_to The value row sums are being compared to, used in the
#'   summary message. Defaults to `1`.
#'
#' @return A `tibble` with `check`, `passed`, and `message` columns,
#'   containing both the original row-level results and the aggregated
#'   summary rows, ordered by check group and row number.
#'
#' @noRd
process_row_sum_results <- function(
    results_df,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    compare_to = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    agg_check_results_df <- results_df |>
        dplyr::group_by(.data$check) |>
        dplyr::group_map(
            \(group_results_df, group_key) {
                complete <- group_key$check == "validate_complete_sum"

                # nolint start: object_usage_linter
                complete_string <- dplyr::if_else(
                    complete,
                    "complete",
                    "incomplete"
                )

                status_string <- dplyr::if_else(
                    complete,
                    cli::format_inline("sum up to {.field {compare_to}}"),
                    cli::format_inline(
                        "have a sum less than {.field {compare_to}}"
                    )
                )
                # nolint end

                msg_pass <- cli::format_inline(
                    c(
                        "All {.emph {complete_string}} {.arg {arg_name}} rows ",
                        "{status_string}."
                    )
                )

                msg_fail <- cli::format_inline(
                    c(
                        "One or more {.emph {complete_string}} ",
                        "{.arg {arg_name}} rows do not {status_string}."
                    )
                )

                summarise_check_results(
                    group_results_df,
                    msg_pass = msg_pass,
                    msg_fail = msg_fail
                )
            },
            .keep = TRUE
        ) |>
        dplyr::bind_rows()

    combine_check_results(results_df, agg_check_results_df)
}

validate_matrix_row_sum <- function(
    x,
    compare_to = 1,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    matrix_rows <- pull_rows(x)

    check_results_df <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            validate_vec_sum(
                x,
                compare_to = compare_to,
                arg_name = arg_name,
                tolerance = tolerance,
                row_num = idx
            )
        }
    ) |>
        dplyr::bind_rows(.id = "id")

    process_row_sum_results(
        check_results_df,
        compare_to = compare_to,
        arg_name = arg_name
    )
}


# Matrix rows do not have a single optimisable value ---------------------

validate_matrix_na_num <- function(
    x,
    arg_name = "trans_constraint"
) {
    matrix_rows <- pull_rows(x)

    check_results_df <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            validate_vec_na_num(
                x,
                arg_name = arg_name,
                row_num = idx
            )
        }
    ) |>
        dplyr::bind_rows(.id = "id")

    process_na_num_results(check_results_df)
}


process_na_num_results <- function(
    results_df,
    arg_name = "trans_constraint"
) {
    msg_pass <- cli::format_inline(
        "All {.arg {arg_name}} rows have a valid number of optimisable values."
    )

    msg_fail <- cli::format_inline(
        c(
            "One or more {.arg {arg_name}} rows have an invalid number of ",
            "optimisable values."
        )
    )

    agg_check_results_df <- summarise_check_results(
        results_df,
        msg_pass = msg_pass,
        msg_fail = msg_fail
    )

    combine_check_results(results_df, agg_check_results_df)
}
