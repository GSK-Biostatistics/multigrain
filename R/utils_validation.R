vec_values_to_string <- function(x) {
    values_string <- x |>
        str_trunc_light() |>
        # we need to use paste() since NAs are contagious in {glue}
        paste(collapse = ", ")

    paste0("[", values_string, "]")

    # TODO could we use  `vec-trunc` here
    # TODO nms <- cli_vec(names(mtcars), list("vec-trunc" = 5))
    # TODO cli_text("Column names: {nms}.")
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
#' aggregated summary row(s) to the row-level results, then orders the
#' combined table so that each check's headline (summary) row comes before
#' its own detail (row-level) rows, sorted by row number. With a single
#' `check` (e.g. upper-bound, non-negative) this simply puts the one summary
#' row first; with multiple `check`s (e.g. complete vs incomplete row sums)
#' the rule applies within each check's group.
#'
#' @param results_df A data frame of row-level results with an `id` column
#'   (the row number, as produced by `dplyr::bind_rows(.id = "id")`).
#' @param agg_check_results_df The aggregated summary row(s), as returned by
#'   `summarise_check_results()` (called once, or once per check group when
#'   there is more than one `check`).
#'
#' @return A `validation_status` tibble containing both the row-level results
#'   and the aggregated summary row(s), with each check's headline row
#'   ordered before its detail rows.
#'
#' @noRd
combine_check_results <- function(results_df, agg_check_results_df) {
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
