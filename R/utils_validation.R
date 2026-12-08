#' Print validation check results
#'
#' Prints one `cli` alert per row of a validation status table, using a
#' success alert for passed checks and a danger alert for failed ones.
#'
#' @param status A data frame with `check` (character), `passed` (logical),
#'   and `message` (character) columns, such as the one returned by
#'   `graph_get_validation_status()`.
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
#' @param message Character vector of messages, e.g. `"Row 2: ..."`.
#' @return Character vector of extracted row numbers (`NA` if no match).
#' @noRd
extract_row_num <- function(message) {
    m <- regexpr("(?<=Row )\\d+", message, perl = TRUE)
    output <- ifelse(m == -1, NA_character_, regmatches(message, m))

    as.integer(output)
}
