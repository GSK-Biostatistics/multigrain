# Helpers ----------------------------------------------------------------
vec_is_complete <- function(x) {
    !is.null(x) && sum(is.na(x)) == 0
}


# Complete vector --------------------------------------------------------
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

# TODO use upper-bound instead of gt

# Values not greater than 1 ----------------------------------------------
validate_vec_gt1 <- function(
    x,
    arg_name = c("hyp_constraint", "hyp_weight"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    # `tolerance` only applies to the upper bound (comparisons to 1): values
    # a hair above 1 are floating-point noise around an expected equality.
    # The lower bound (>= 0, see `validate_vec_lt0()`) is a hard
    # constraint with no equivalent "expected equality" to be tolerant of,
    # so negative values are never accepted regardless of tolerance.
    failed <- any(x - 1 > tolerance, na.rm = TRUE)

    msg_fail <- glue::glue(
        "Some {{.arg {arg_name}}} values are greater than {{.field 1}}."
    )

    msg_pass <- glue::glue(
        "All {{.arg {arg_name}}} values are less than or equal to {{.field 1}}."
    )

    check_result_tibble(
        check = "vec_gt1",
        passed = !failed,
        message = if (failed) msg_fail else msg_pass
    )
}

# TODO use lower-bound instead of lt

# Values not less than 0 -------------------------------------------------
validate_vec_lt0 <- function(
    x,
    arg_name = c("hyp_constraint", "hyp_weight")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- all(x >= 0, na.rm = TRUE)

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


# Vector sum for complete vectors ----------------------------------------
validate_vec_complete_sum <- function(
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
        check = "vec_complete_sum",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}

# Incomplete vectors checks ----------------------------------------------
validate_vec_na_num <- function(
    x,
    arg_name = "hyp_constraint"
) {
    number_nas <- sum(is.na(x))

    failed <- number_nas == 1

    msg_fail <- glue::glue(
        "{{.arg {arg_name}}} cannot have a single optimisable \\
        (i.e. {{.code NA}}) value."
    )

    msg_pass <- glue::glue(
        "{{.arg {arg_name}}} is defined for optimising \\
        {cli::col_blue(number_nas)} weights."
    )

    check_result_tibble(
        check = "vec_na_num",
        passed = !failed,
        message = if (failed) msg_fail else msg_pass
    )
}


# Vector sum for incomplete vectors --------------------------------------

validate_vec_incomplete_sum <- function(
    x,
    compare_to = 1,
    arg_name = c("hyp_constraint", "hyp_weight"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    vec_sum <- sum(x, na.rm = TRUE)

    # TODO there is no scenario in which both of these are false when vec_sum is around 1
    # if the tolerance is high, then the sum is judged to be equal to 1,
    # if the tolerance is low, then the difference will likely be higher than
    # the tolerance
    # this becomes strictly a vec_sum < 1 condition and we do not need tolerance
    failed <- (vec_sum - compare_to > tolerance) ||
        isTRUE(
            check_equal(
                vec_sum,
                compare_to = compare_to,
                tolerance = tolerance
            )
        )

    # TODO rewrite the implementation with passed <- vec_sum < compare_to
    msg_pass <- glue::glue(
        "The sum of {{.arg {arg_name}}} is less than {{.field {compare_to}}}."
    )

    msg_fail <- glue::glue(
        "The sum of {{.arg {arg_name}}} is equal to or greater than \\
        {{.field {compare_to}}}."
    )

    check_result_tibble(
        check = "vec_incomplete_sum",
        passed = !failed,
        message = if (failed) msg_fail else msg_pass
    )
}

validate_vec_sum <- function(
    x,
    compare_to = 1,
    arg_name = c("hyp_constraint", "hyp_weight"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    vec_complete <- vec_is_complete(x)

    if (vec_complete) {
        validate_vec_complete_sum(
            x,
            compare_to = compare_to,
            arg_name = arg_name,
            tolerance = tolerance
        )
    } else {
        validate_vec_incomplete_sum(
            x,
            compare_to = compare_to,
            arg_name = arg_name,
            tolerance = tolerance
        )
    }
}
