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

#' Build a list of check results
#'
#' @param check (string) check name
#' @param passed (boolean) whether the check passed or failed
#' @param message (string) message to display in the console
#'
#' @return A list composed of the 3 arguments passed.
#'
#' @noRd
check_result <- function(check, passed, message) {
    tibble::tibble(
        check = check,
        passed = passed,
        message = message
    )
}
