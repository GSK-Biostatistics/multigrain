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
            complete = .data$check == "vec_complete_sum",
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

aggregate_upper_bound_results <- function(
    results_df,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    upper_bound_value = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    msg_pass <- glue::glue(
        "All {{.arg {arg_name}}} values are less than or equal to \\
            {{.field {upper_bound_value}}}."
    )

    msg_fail <- glue::glue(
        "One or more {{.arg {arg_name}}} values are greater than \\
            {{.field {upper_bound_value}}}."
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
