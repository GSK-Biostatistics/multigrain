# `validation_status` class -----------------------------------------------

## Constructor --------------------------------------------------------------

#' Low-level `validation_status` constructor
#'
#' @param check Character vector of check identifiers.
#' @param passed Logical vector indicating whether each check passed.
#' @param message Character vector of (`cli`-formatted) messages.
#'
#' @return A `validation_status` object (a `tibble` subclass).
#'
#' @noRd
new_validation_status <- function(
    check = character(),
    passed = logical(),
    message = character(),
    is_detail = logical()
) {
    stopifnot(
        is.character(check),
        is.logical(passed),
        is.character(message),
        is.logical(is_detail)
    )

    tibble::new_tibble(
        list(
            check = check,
            passed = passed,
            message = message,
            is_detail = is_detail
        ),
        class = "validation_status"
    )
}


## Mid-level (dev-facing) helper -----------------------------------------

#' Build a `validation_status` object
#'
#' Collects the result of one or more validation checks (as produced by the
#' various `validate_*()` functions) into a single `validation_status`
#' object: a `tibble` subclass with `check`, `passed`, and `message` columns.
#'
#' @param check The name of the check, as a character vector.
#' @param passed Has the check passed (`TRUE`) or failed (`FALSE`)?
#' @param message The console message(s) to display, as a character vector
#'   (or coercible to one).
#' @param is_detail Is the check a detail check (`TRUE`) or headline (`FALSE`).
#'   Row-wise validation functions for matrices produce detail checks which are
#'   then aggregate into headline. Detail checks are printed with a 2-spaces
#'   indent and a bullet (as opposed to a tick or an x for headline checks).
#'
#' @return A `validation_status` object with `check`, `passed`, and `message`
#'   columns.
#'
#' @noRd
validation_status <- function(check, passed, message, is_detail = FALSE) {
    arg_lengths <- lengths(
        list(
            check = check,
            passed = passed,
            message = message,
            is_detail = is_detail
        )
    )

    if (length(unique(arg_lengths)) > 1) {
        cli::cli_abort(
            "{.arg check}, {.arg passed}, {.arg message} and {.arg is_detail} \\
            must have the same length."
        )
    }

    new_validation_status(
        check = check,
        passed = passed,
        message = as.character(message),
        is_detail = is_detail
    )
}


## Accessors --------------------------------------------------------------

#' Did every check in a `validation_status` pass?
#'
#' @param x A `validation_status` object.
#'
#' @return A single logical value.
#'
#' @noRd
all_passed <- function(x) {
    all(x$passed)
}


## Print method -------------------------------------------------------------

#' Print a `validation_status`
#'
#' Prints one `cli` alert per row of a `validation_status`, using a success
#' alert for passed checks and a danger alert for failed ones. Detail rows
#' (messages starting with `"Row"`) are printed as indented bullets instead.
#' Passing detail rows are omitted, since the headline row they belong to
#' already reports that every row passed; detail is only useful for
#' localising failures.
#'
#' @param x A `validation_status` object.
#' @param ... Unused, included for compatibility with the `print()` generic.
#'
#' @return `x`, invisibly.
#'
#' @export
#'
#' @noRd
print.validation_status <- function(x, ...) {
    status_detail_df <- x |>
        dplyr::filter(!.data$is_detail | !.data$passed) |>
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

    invisible(x)
}


# Cast to `validation_status` --------------------------------------------

#' Cast a tibble or a list to `validation_status`
#'
#' Builds a `validation_status` object from any list-like `x` with `check`,
#' `passed`, and `message` elements. `is_detail` is optional and defaults to
#' `FALSE` for every row when missing.
#'
#' @param x A list, data frame, or similar object with `check`, `passed`,
#'   `message`, and (optionally) `is_detail` elements.
#'
#' @return A `validation_status` object.
#'
#' @noRd
as_validation_status <- function(x) {
    validation_status(
        check = x$check,
        passed = x$passed,
        message = x$message,
        is_detail = x$is_detail %||% rep(FALSE, length(x$check))
    )
}
