#' Print validation check results
#'
#' Prints one `cli` alert per row of a validation status table, using a
#' success alert for passed checks and a danger alert for failed ones.
#' Detail rows (messages starting with `"Row"`) are printed as indented
#' bullets instead.
#'
#' @param status A data frame with `check` (character), `passed` (logical),
#'   and `message` (character) columns, such as the one returned by
#'   `graph_get_validation_status()`.
#'
#' @return `status`, invisibly.
#'
#' @noRd
print_validation_status <- function(status) {
    status_detail_df <- status |>
        dplyr::mutate(
            is_detail = startsWith(.data$message, "Row")
        ) |>
        dplyr::select("passed", "message", "is_detail")

    purrr::pwalk(
        status_detail_df,
        \(passed, message, is_detail) {
            if (is_detail) {
                cli::cli_div(
                    theme = list(
                        ul = list(
                            `margin-left` = 2,
                            before = ""
                        )
                    )
                )
                ulid <- cli::cli_ul()
                cli::cli_li(message)
                cli::cli_end(ulid)
            } else if (isTRUE(passed)) {
                cli::cli_alert_success(message)
            } else {
                cli::cli_alert_danger(message)
            }
        }
    )

    invisible(status)
}

#' Build a tibble of check results
#'
#' @param check The name of the check as a character
#' @param passed Has the check passed (`TRUE`) or failed (`FALSE`)
#' @param message The console message
#'
#' @return A `tibble` with the 3 inputs (`check`, `passed`, and `message`) as
#' columns.
#'
#' @noRd
check_result_tibble <- function(check, passed, message) {
    tibble::tibble(
        check = check,
        passed = passed,
        message = as.character(message)
    )
}

#' Extract the row number from a check message
#'
#' For matrix validation some checks are run row-wise and the results accumulate
#' in a tibble. This tibble is then aggregated into 1 or 2 rows (depending on
#' the matrix having both complete and incomplete rows). The row gets recorded
#' during the row check, but not available when producing the final output
#' (where it is needed for reordering).
#'
#' @param message Character vector of messages, e.g. `"Row 2: ..."`.
#'
#' @return Integer vector of extracted row numbers (`NA` if no match).
#'
#' @noRd
extract_row_num <- function(message) {
    m <- regexpr("(?<=Row )\\d+", message, perl = TRUE)
    output <- ifelse(m == -1, NA_character_, regmatches(message, m))

    as.integer(output)
}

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

    results_df |>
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
            message = as.character(.data$msg)
        ) |>
        dplyr::select("check", "passed", "message")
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
        compare_to = compare_to,
        arg_name = arg_name
    )

    dplyr::bind_rows(results_df, agg_check_results_df) |>
        dplyr::mutate(
            row_num = extract_row_num(message)
        ) |>
        dplyr::group_by(.data$check) |>
        dplyr::mutate(
            group = min(.data$row_num, na.rm = TRUE)
        ) |>
        dplyr::ungroup() |>
        dplyr::mutate(
            row_num = dplyr::if_else(
                is.na(.data$row_num),
                0,
                .data$row_num
            )
        ) |>
        dplyr::arrange(.data$group, .data$row_num) |>
        dplyr::select(-"row_num", -"group")
}

vec_values_to_string <- function(x) {
    values_string <- x |>
        str_trunc_light() |>
        # we need to use paste() since NAs are contagious in {glue}
        paste(collapse = ", ")

    paste0("[", values_string, "]")
}
