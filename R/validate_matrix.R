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

    msg_pass <- glue::glue("{{.arg {arg_name}}} is a square matrix.")

    msg_fail <- glue::glue("{{.arg {arg_name}}} is not a square matrix.")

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
        "{.arg {arg_name}} must have {.field {m}} rows and {.field {m}} \\
        columns. It has {cli::col_red(matrix_dims[1])} rows and \\
        {cli::col_red(matrix_dims[2])} columns.",
        keep_whitespace = FALSE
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
        "One or more values on the {.arg {arg_name}} diagonal are not \\
        {.field 0}.",
        keep_whitespace = FALSE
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

    msg_pass <- glue::glue(
        "No {{.arg {arg_name}}} rows contain missing values."
    )

    msg_fail <- glue::glue(
        "One or more {{.arg {arg_name}}} rows contain missing values."
    )

    validation_status(
        check = "validate_complete",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


#' Summarise row-level check results into one row per check
#'
#' Shared aggregation step used by the row-wise matrix validators
#' (`validate_matrix_upper_bound()`, `validate_matrix_non_negative()`): groups
#' row-level results by `check`, computes whether every row passed, and
#' attaches a single pass/fail message.
#'
#' @param results_df A data frame with `check` (character) and `passed`
#'   (logical) columns, one row per checked matrix row.
#' @param msg_pass,msg_fail Pre-formatted messages to use when every row
#'   passed / when one or more rows failed, respectively.
#'
#' @return A `validation_status` tibble with one row per unique `check`.
#'
#' @noRd
summarise_check_results <- function(results_df, msg_pass, msg_fail) {
    output <- results_df |>
        dplyr::group_by(.data$check) |>
        dplyr::summarise(
            passed = all(.data$passed)
        ) |>
        dplyr::ungroup() |>
        dplyr::mutate(
            message = dplyr::if_else(
                .data$passed,
                msg_pass,
                msg_fail
            ),
            is_detail = FALSE
        )

    as_validation_status(output)
}

#' Combine row-level and aggregated check results
#'
#' Shared "process" step used by the row-wise matrix validators: appends the
#' aggregated summary row(s) to the row-level results and orders the combined
#' table.
#'
#' @param results_df A data frame of row-level results with an `id` column
#'   (the row number, as produced by `dplyr::bind_rows(.id = "id")`).
#' @param agg_check_results_df The aggregated summary row(s), as returned by
#'   `summarise_check_results()` or a check-specific aggregator such as
#'   `aggregate_row_sum_results()`.
#' @param position How to order the summary row(s) relative to the row-level
#'   results: `"first"` puts every summary row before all row-level results
#'   (appropriate when there is a single check); `"before_group"` puts each
#'   check's summary row immediately before its own row-level results,
#'   sorted by row number (appropriate when `results_df` contains more than
#'   one `check`, e.g. complete vs incomplete row sums).
#'
#' @return A `validation_status` tibble containing both the row-level results
#'   and the aggregated summary row(s), ordered per `position`.
#'
#' @noRd
combine_check_results <- function(
    results_df,
    agg_check_results_df,
    position = c("first", "before_group")
) {
    position <- rlang::arg_match(position)

    combined <- dplyr::bind_rows(results_df, agg_check_results_df)

    if (position == "first") {
        output <- combined |>
            tidyr::replace_na(
                list(id = "0")
            ) |>
            dplyr::mutate(
                id = as.numeric(.data$id)
            ) |>
            dplyr::arrange(.data$id) |>
            dplyr::select(-"id")
    } else {
        output <- combined |>
            dplyr::group_by(.data$check) |>
            dplyr::mutate(
                group = min(.data$id, na.rm = TRUE)
            ) |>
            dplyr::ungroup() |>
            dplyr::mutate(
                id = dplyr::if_else(
                    is.na(.data$id),
                    0,
                    as.numeric(.data$id)
                )
            ) |>
            dplyr::arrange(.data$group, .data$id) |>
            dplyr::select(-"id", -"group")
    }

    as_validation_status(output)
}


# Matrix values are not greater than 1 -----------------------------------

#' Aggregate per-vector upper-bound check results into one row per check
#'
#' Summarise a table of vector-level (matrix row-wise) upper-bound validation
#' check results (one row per checked vector) into a single row, with a
#' human-readable message describing whether all values passed.
#'
#' Used inside `process_upper_bound_results()`.
#'
#' @param results_df A data frame with `check` (character) and `passed`
#'   (logical) columns, as returned by `validate_vec_upper_bound()`.
#' @param arg_name The name of the argument being validated, used in the
#'   summary message. Either `"trans_constraint"` or `"trans_matrix"` (checked
#'   by the corresponding `process_*()` wrapper).
#' @param upper_bound_value The value values are being compared against,
#'   used in the summary message. Defaults to `1`.
#'
#' @return A `tibble` with one row per unique `check`, and `check`, `passed`,
#'   `message`, and `is_detail` columns.
#'
#' @noRd
aggregate_upper_bound_results <- function(
    results_df,
    arg_name,
    upper_bound_value = 1
) {
    msg_pass <- cli::format_inline(
        "All {.arg {arg_name}} values are less than or equal to \\
        {.field {upper_bound_value}}.",
        keep_whitespace = FALSE
    )

    msg_fail <- cli::format_inline(
        "One or more {.arg {arg_name}} values are greater than \\
        {.field {upper_bound_value}}.",
        keep_whitespace = FALSE
    )

    summarise_check_results(
        results_df,
        msg_pass = msg_pass,
        msg_fail = msg_fail
    )
}


#' Combine row-level and aggregated upper-bound check results
#'
#' Appends an aggregated summary row (via `aggregate_upper_bound_results()`)
#' to the row-level results, then orders rows so that the summary row appears
#' first, followed by its individual row-level results in row-number order.
#'
#' @inheritParams aggregate_upper_bound_results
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

    agg_check_results_df <- aggregate_upper_bound_results(
        results_df,
        arg_name = arg_name,
        upper_bound_value = upper_bound_value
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

#' Aggregate per-vector non-negative check results into one row per check
#'
#' Summarise a table of vector-level (matrix row-wise) non-negative validation
#' check results (one row per checked vector) into a single row, with a
#' human-readable message describing whether all values passed.
#'
#' Used inside `process_non_negative_results()`.
#'
#' @param results_df A data frame with `check` (character) and `passed`
#'   (logical) columns, as returned by `validate_vec_non_negative()`.
#' @param arg_name The name of the argument being validated, used in the
#'   summary message. Either `"trans_constraint"` or `"trans_matrix"` (checked
#'   by the corresponding `process_*()` wrapper).
#'
#' @return A `tibble` with one row per unique `check`, and `check`, `passed`,
#'   `message`, and `is_detail` columns.
#'
#' @noRd
aggregate_non_negative_results <- function(
    results_df,
    arg_name
) {
    msg_pass <- cli::format_inline(
        "All {.arg {arg_name}} values are greater than or equal to {.field 0}."
    )

    msg_fail <- cli::format_inline(
        "One or more {.arg {arg_name}} values are less than {.field 0}."
    )

    summarise_check_results(
        results_df,
        msg_pass = msg_pass,
        msg_fail = msg_fail
    )
}

#' Combine row-level and aggregated non-negative check results
#'
#' Appends an aggregated summary row (via `aggregate_non_negative_results()`)
#' to the row-level results, then orders rows so that the summary row appears
#' first, followed by its individual row-level results in row-number order.
#'
#' @inheritParams aggregate_non_negative_results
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

    agg_check_results_df <- aggregate_non_negative_results(
        results_df,
        arg_name = arg_name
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

#' Aggregate per-row sum check results into one row per check
#'
#' Collapses a table of row-level row-sum validation results (one row per
#' checked vector/row) into a single summary row per `check` (complete vs
#' incomplete row as applicable), with a human-readable message describing
#' whether all rows passed.
#'
#' Used inside `process_row_sum_results()`.
#'
#' @param results_df A data frame with `check` (character), `passed`
#'   (logical), and `message` (character) columns, such as the one returned
#'   by row-sum validation checks (e.g. containing a `"vec_complete_sum"`
#'   check).
#' @param arg_name The name of the argument being validated, used in the
#'   summary message. Either `"trans_constraint"` or `"trans_matrix"` (checked
#'   by the corresponding `process_*()` wrapper).
#' @param compare_to The value row sums are being compared to, used in the
#'   summary message. Defaults to `1`.
#'
#' @return A `tibble` with one row per unique `check`, and `check`, `passed`,
#'   and `message` columns.
#'
#' @noRd
aggregate_row_sum_results <- function(
    results_df,
    arg_name,
    compare_to = 1
) {
    output <- results_df |>
        dplyr::group_by(.data$check) |>
        dplyr::summarise(
            passed = all(.data$passed)
        ) |>
        dplyr::ungroup() |>
        dplyr::mutate(
            complete = .data$check == "validate_complete_sum",
            complete_string = dplyr::if_else(
                .data$complete,
                "complete",
                "incomplete"
            ),
            status_string = dplyr::if_else(
                .data$complete,
                glue::glue("sum up to {{.field {compare_to}}}"),
                glue::glue("have a sum less than {{.field {compare_to}}}")
            ),
            msg = dplyr::if_else(
                .data$passed,
                glue::glue(
                    "All {{.emph {complete_string}}} {{.arg {arg_name}}} rows \\
                    {status_string}."
                ),
                glue::glue(
                    "One or more {{.emph {complete_string}}} \\
                    {{.arg {arg_name}}} rows do not {status_string}."
                )
            ),
            message = as.character(.data$msg),
            is_detail = FALSE
        ) |>
        dplyr::select("check", "passed", "message", "is_detail")

    as_validation_status(output)
}


#' Combine row-level and aggregated row-sum check results
#'
#' Appends an aggregated summary row (via `aggregate_row_sum_results()`) for
#' each `check` to the row-level results, then orders rows so that each
#' check's summary row appears immediately before its individual row-level
#' results, sorted by row number.
#'
#' @inheritParams aggregate_row_sum_results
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

    agg_check_results_df <- aggregate_row_sum_results(
        results_df,
        arg_name = arg_name,
        compare_to = compare_to
    )

    combine_check_results(
        results_df,
        agg_check_results_df,
        position = "before_group"
    )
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
