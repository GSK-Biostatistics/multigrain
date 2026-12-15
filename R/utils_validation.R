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
#' @param compare_to The value row sums are being compared to, used in the
#'   summary message. Defaults to `1`.
#'
#' @return A `tibble` with one row per unique `check`, and `check`, `passed`,
#'   and `message` columns.
#'
#' @noRd
aggregate_row_sum_results <- function(
    results_df,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    compare_to = 1
) {
    arg_name <- rlang::arg_match(arg_name)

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

    output <- dplyr::bind_rows(results_df, agg_check_results_df) |>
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

    as_validation_status(output)
}

vec_values_to_string <- function(x) {
    values_string <- x |>
        str_trunc_light() |>
        # we need to use paste() since NAs are contagious in {glue}
        paste(collapse = ", ")

    paste0("[", values_string, "]")
}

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
#'   summary message. One of `"trans_constraint"` or `"trans_matrix"`.
#' @param upper_bound_value The value values are being compared against,
#'   used in the summary message. Defaults to `1`.
#'
#' @return A `tibble` with one row per unique `check`, and `check`, `passed`,
#'   `message`, and `is_detail` columns.
#'
#' @noRd
aggregate_upper_bound_results <- function(
    results_df,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    upper_bound_value = 1
) {
    arg_name <- rlang::arg_match(arg_name)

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

    output <- dplyr::bind_rows(results_df, agg_check_results_df) |>
        tidyr::replace_na(
            list(id = "0")
        ) |>
        dplyr::mutate(
            id = as.numeric(.data$id)
        ) |>
        dplyr::arrange(.data$id) |>
        dplyr::select(-"id")

    as_validation_status(output)
}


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
#'   summary message. One of `"trans_constraint"` or `"trans_matrix"`.
#'
#' @return A `tibble` with one row per unique `check`, and `check`, `passed`,
#'   `message`, and `is_detail` columns.
#'
#' @noRd
aggregate_non_negative_results <- function(
    results_df,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    )
) {
    arg_name <- rlang::arg_match(arg_name)

    msg_pass <- cli::format_inline(
        "All {.arg {arg_name}} values are greater than or equal to {.field 0}."
    )

    msg_fail <- cli::format_inline(
        "One or more {.arg {arg_name}} values are less than {.field 0}."
    )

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

    output <- dplyr::bind_rows(results_df, agg_check_results_df) |>
        tidyr::replace_na(
            list(id = "0")
        ) |>
        dplyr::mutate(
            id = as.numeric(.data$id)
        ) |>
        dplyr::arrange(.data$id) |>
        dplyr::select(-"id")

    as_validation_status(output)
}
