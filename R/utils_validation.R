#' Print validation check results
#'
#' Prints one `cli` alert per row of a validation status table, using a
#' success alert for passed checks and a danger alert for failed ones.
#'
#' @param status A data frame with `check` (character), `passed` (logical),
#'   and `message` (character) columns, such as the one returned by
#'   `validation_status()`.
#'
#' @return `status`, invisibly.
#'
#' @noRd
print_validation_status <- function(status) {
    purrr::walk2(
        status$passed,
        status$message,
        ~ if (isTRUE(.x)) {
            cli::cli_alert_success(.y)
        } else {
            cli::cli_alert_danger(.y)
        }
    )

    invisible(status)
}


get_validation_status <- function(x) {
    # check_multigrain_graph(x) || check_graph_constraint()
    attr(x, "validation_status")
}

check_result <- function(check, passed, message) {
    list(
        check = check,
        passed = passed,
        message = message
    )
}
