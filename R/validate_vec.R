#' Generic vector validation functions
#'
#' A family of validators for a numeric vector (e.g. `hyp_constraint` or
#' `hyp_weight`), each returning a 1-row `check_result_tibble()` with a
#' `passed` flag and a `cli`-formatted message:
#'   * `validate_vec_complete()`: checks the vector has no missing values.
#'   * `validate_vec_upper_bound()`: checks no value exceeds
#'   `upper_bound_value`, within `tolerance`.
#'   * `validate_vec_non_negative()`: checks all values are greater than or
#'   equal to `lower_bound_value`.
#'   * `validate_vec_sum()`: checks the vector sums to `compare_to`, within
#'   `tolerance`.
#'
#' @param x A numeric vector.
#' @param arg_name The name of the argument being validated, used in the
#'   returned message.
#'
#' @returns A 1-row tibble with `check`, `passed`, and `message` columns.
#' @name validate_vec
NULL

# Complete vector --------------------------------------------------------
#' @rdname validate_vec
#' @noRd
validate_vec_complete <- function(
    x,
    arg_name = c("hyp_constraint", "hyp_weight")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- !anyNA(x)

    msg_pass <- glue::glue(
        "{{.arg {arg_name}}} does not contain missing values."
    )
    msg_fail <- glue::glue("{{.arg {arg_name}}} contains missing values.")

    check_result_tibble(
        check = "vec_complete",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Values not greater than an upper bound ---------------------------------
#' @rdname validate_vec
#' @noRd
validate_vec_upper_bound <- function(
    x,
    upper_bound_value = 1,
    arg_name = c("hyp_constraint", "hyp_weight"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    # `tolerance` only applies to the upper bound (e.g. comparisons to 1):
    # values a hair above the upper bound are floating-point noise around an
    # expected equality. The lower bound (>= 0, see
    # `validate_vec_non_negative()`) is a hard constraint with no equivalent
    # "expected equality" to be tolerant of, so negative values are never
    # accepted regardless of tolerance.
    failed <- any(x - upper_bound_value > tolerance, na.rm = TRUE)

    msg_fail <- glue::glue(
        "Some {{.arg {arg_name}}} values are greater than \\
        {{.field {upper_bound_value}}}."
    )

    msg_pass <- glue::glue(
        "All {{.arg {arg_name}}} values are less than or equal to \\
        {{.field {upper_bound_value}}}."
    )

    check_result_tibble(
        check = "vec_upper_bound",
        passed = !failed,
        message = if (failed) msg_fail else msg_pass
    )
}


# Values are not negative ------------------------------------------------
#' @rdname validate_vec
#' @noRd
validate_vec_non_negative <- function(
    x,
    lower_bound_value = 0,
    arg_name = c("hyp_constraint", "hyp_weight")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- all(x >= lower_bound_value, na.rm = TRUE)

    msg_pass <- glue::glue(
        "All {{.arg {arg_name}}} values are greater than or equal to \\
        {{.field 0}}."
    )

    msg_fail <- glue::glue(
        "Some {{.arg {arg_name}}} values are less than {{.field 0}}."
    )

    check_result_tibble(
        check = "vec_lt0",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Validate the vector sum ------------------------------------------------

#' @rdname validate_vec
#' @noRd
validate_vec_sum <- function(
    x,
    compare_to = 1,
    arg_name = c("hyp_constraint", "hyp_weight"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    # comparison to 1 only makes sense for complete vectors
    # incomplete vectors should never sum to 1
    # -> we do not pass na.rm = TRUE
    vec_sum <- sum(x)

    passed <- isTRUE(
        check_equal(
            vec_sum,
            compare_to = compare_to,
            tolerance = tolerance
        )
    )

    msg_pass <- glue::glue(
        "The sum of {{.arg {arg_name}}} is {{.field {compare_to}}}."
    )

    msg_fail <- glue::glue(
        "The sum of {{.arg {arg_name}}} is not {{.field {compare_to}}}."
    )

    check_result_tibble(
        check = "vec_sum",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}
