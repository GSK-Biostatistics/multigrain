#' Generic vector validation functions
#'
#' A family of validators for a numeric vector (e.g. `hyp_constraint` or
#' `hyp_weight`), each returning a 1-row `validation_status` with a
#' `passed` flag and a `cli`-formatted message:
#'   * `validate_vec_complete()`: checks the vector has no missing values.
#'   * `validate_vec_upper_bound()`: checks no value exceeds
#'   `upper_bound_value`, within `tolerance`.
#'   * `validate_vec_non_negative()`: checks all values are greater than or
#'   equal to `0`.
#'   * `validate_vec_complete_sum()`: checks the sum of a complete vector is
#'   equal to `compare_to`, within `tolerance`.
#'   * `validate_vec_incomplete_sum()`: checks the sum of an incomplete vector
#'   is strictly less than `compare_to` (no tolerance).
#'
#' @param x A numeric vector.
#' @param arg_name The name of the argument being validated, used in the
#'   returned message.
#'
#' @returns A 1-row tibble with `check`, `passed`, and `message` columns.
#' @name validate_vec
#' @noRd
NULL

# Complete vector --------------------------------------------------------

validate_vec_complete <- function(
    x,
    arg_name = c("hyp_constraint", "hyp_weight")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- !anyNA(x)

    msg_pass <- cli::format_inline(
        "{.arg {arg_name}} does not contain missing values."
    )

    msg_fail <- cli::format_inline("{.arg {arg_name}} contains missing values.")

    validation_status(
        check = "validate_complete",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Values not greater than an upper bound ---------------------------------

validate_vec_upper_bound <- function(
    x,
    upper_bound_value = 1,
    arg_name = c(
        "hyp_constraint",
        "hyp_weight",
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps),
    row_num = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    # `tolerance` only applies to the upper bound (e.g. comparisons to 1):
    # values a hair above the upper bound are floating-point noise around an
    # expected equality. The lower bound (>= 0, see
    # `validate_vec_non_negative()`) is a hard constraint with no equivalent
    # "expected equality" to be tolerant of, so negative values are never
    # accepted regardless of tolerance.
    failed <- any(x - upper_bound_value > tolerance, na.rm = TRUE)

    # nolint start: object_usage_linter
    offending_values <- x[!is.na(x) & x - upper_bound_value > tolerance]
    num_offending_values <- length(offending_values)

    vec_validation <- startsWith(arg_name, "hyp_")
    values_string <- vec_values_to_string(x)
    # nolint end

    if (vec_validation) {
        msg_pass <- cli::format_inline(
            c(
                "All {.arg {arg_name}} values are less than or equal to ",
                "{.field {upper_bound_value}}."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "One or more {.arg {arg_name}} values are greater than ",
                "{.field {upper_bound_value}}."
            )
        )
    } else {
        msg_pass <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} all values are ",
                "less than or equal to {.field {upper_bound_value}}."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} has ",
                "{cli::no(num_offending_values)} value{?s} greater than ",
                "{.field {upper_bound_value}}: ",
                "{cli::col_red(offending_values)}."
            )
        )
    }

    validation_status(
        check = "validate_upper_bound",
        passed = !failed,
        message = if (failed) msg_fail else msg_pass,
        is_detail = !vec_validation
    )
}


# Values are not negative ------------------------------------------------

validate_vec_non_negative <- function(
    x,
    arg_name = c(
        "hyp_constraint",
        "hyp_weight",
        "trans_constraint",
        "trans_matrix"
    ),
    row_num = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- all(x >= 0, na.rm = TRUE)

    # nolint start: object_usage_linter
    offending_values <- x[!is.na(x) & x < 0]
    num_offending_values <- length(offending_values)

    vec_validation <- startsWith(arg_name, "hyp_")
    values_string <- vec_values_to_string(x)
    # nolint end

    if (vec_validation) {
        msg_pass <- cli::format_inline(
            c(
                "All {.arg {arg_name}} values are greater than or equal to ",
                "{.field 0}."
            )
        )

        msg_fail <- cli::format_inline(
            "One or more {.arg {arg_name}} values are less than {.field 0}."
        )
    } else {
        msg_pass <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} all values are ",
                "greater than or equal to {.field 0}."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} has ",
                "{cli::no(num_offending_values)} value{?s} less than ",
                "{.field {0}}: {cli::col_red(offending_values)}."
            )
        )
    }

    validation_status(
        check = "validate_non_negative",
        passed = passed,
        message = if (passed) msg_pass else msg_fail,
        is_detail = !vec_validation
    )
}


# Validate the sum of a complete vector ----------------------------------

validate_vec_complete_sum <- function(
    x,
    compare_to = 1,
    arg_name = c(
        "hyp_constraint",
        "hyp_weight",
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps),
    row_num = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    # comparison to 1 only makes sense for complete vectors; incomplete vectors
    # should never sum to 1 -> we do not pass na.rm = TRUE
    vec_sum <- sum(x)

    passed <- isTRUE(
        check_equal(
            vec_sum,
            compare_to = compare_to,
            tolerance = tolerance
        )
    )

    vec_validation <- startsWith(arg_name, "hyp_")
    values_string <- vec_values_to_string(x) # nolint: object_usage_linter

    if (vec_validation) {
        msg_pass <- cli::format_inline(
            c(
                "{.arg {arg_name}} is {.emph complete} and sums up to ",
                "{.field {compare_to}}."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "{.arg {arg_name}} is {.emph complete} and does not sum up ",
                "to {.field {compare_to}}."
            )
        )
    } else {
        msg_pass <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} has a sum of ",
                "{.field {compare_to}}."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} has a sum of ",
                "{cli::col_red(vec_sum)}."
            )
        )
    }

    validation_status(
        check = "validate_complete_sum",
        passed = passed,
        message = if (passed) msg_pass else msg_fail,
        is_detail = !vec_validation
    )
}


# Validate the sum of an incomplete vector -------------------------------
validate_vec_incomplete_sum <- function(
    x,
    compare_to = 1,
    arg_name = c(
        "hyp_constraint",
        "hyp_weight",
        "trans_constraint",
        "trans_matrix"
    ),
    row_num = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    vec_sum <- sum(x, na.rm = TRUE)

    passed <- isTRUE(anyNA(x)) && vec_sum < compare_to

    vec_validation <- startsWith(arg_name, "hyp_")
    values_string <- vec_values_to_string(x) # nolint: object_usage_linter

    if (vec_validation) {
        msg_pass <- cli::format_inline(
            c(
                "The sum of the {.emph incomplete} {.arg {arg_name}} is less ",
                "than {.field {compare_to}}."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "The sum of the {.emph incomplete} {.arg {arg_name}} is ",
                "greater than or equal to {.field {compare_to}}."
            )
        )
    } else {
        msg_pass <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} has a sum of ",
                "{.field {vec_sum}}."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} has a sum of ",
                "{cli::col_red(vec_sum)}."
            )
        )
    }

    validation_status(
        check = "validate_incomplete_sum",
        passed = passed,
        message = if (passed) msg_pass else msg_fail,
        is_detail = !vec_validation
    )
}

vec_is_complete <- function(x) {
    !anyNA(x)
}

validate_vec_sum <- function(
    x,
    compare_to = 1,
    arg_name = c(
        "hyp_constraint",
        "hyp_weight",
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps),
    row_num = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    if (vec_is_complete(x)) {
        validate_vec_complete_sum(
            x = x,
            compare_to = compare_to,
            arg_name = arg_name,
            tolerance = tolerance,
            row_num = row_num
        )
    } else {
        validate_vec_incomplete_sum(
            x = x,
            compare_to = compare_to,
            arg_name = arg_name,
            row_num = row_num
        )
    }
}

validate_vec_na_num <- function(
    x,
    arg_name = c("hyp_constraint", "trans_constraint"),
    row_num = 1
) {
    arg_name <- rlang::arg_match(arg_name)

    number_nas <- sum(is.na(x))

    failed <- number_nas == 1

    vec_validation <- startsWith(arg_name, "hyp_")
    values_string <- vec_values_to_string(x) # nolint: object_usage_linter

    if (vec_validation) {
        msg_pass <- cli::format_inline(
            c(
                "{.arg {arg_name}} is defined for optimising ",
                "{cli::col_blue(number_nas)} weights."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "{.arg {arg_name}} cannot have a single optimisable ",
                "(i.e. {.code NA}) value."
            )
        )
    } else {
        # TODO revisit (is it still worth it building these messages since
        # they will never be printed - by default detail passing messages are
        # not)
        # TODO check other vec validation detail functions for which msg_pass
        # never gets printed
        msg_pass <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} contains ",
                "{.field {cli::no(number_nas)}} {.code NA}s."
            )
        )

        msg_fail <- cli::format_inline(
            c(
                "Row {row_num}: {cli::col_blue(values_string)} contains ",
                "{cli::col_red('a single')} {.code NA}."
            )
        )
    }

    validation_status(
        check = "validate_na_num",
        passed = !failed,
        message = if (failed) msg_fail else msg_pass,
        is_detail = !vec_validation
    )
}
