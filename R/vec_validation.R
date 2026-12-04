# Complete vector --------------------------------------------------------
validate_vec_complete <- function(
    x,
    arg_name = c("hyp_constraint", "hyp_weight")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- !anyNA(x)
    if (passed) {
        msg <- glue::glue(
            "{{.arg {arg_name}}} does not contain missing values."
        )
    } else {
        msg <- glue::glue(
            "{{.arg {arg_name}}} contains missing values."
        )
    }

    check_result_tibble(
        check = "vec_complete",
        passed = passed,
        message = msg
    )
}


# Values not greater than 1 ----------------------------------------------
validate_vec_gt1 <- function(
    x,
    arg_name = c("hyp_constraint", "hyp_weight"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    # `tolerance` only applies to the upper bound (comparisons to 1): values
    # a hair above 1 are floating-point noise around an expected equality.
    # The lower bound (>= 0, see `validate_hyp_weight_lt0()`) is a hard
    # constraint with no equivalent "expected equality" to be tolerant of,
    # so negative values are never accepted regardless of tolerance.
    failed <- any(x - 1 > tolerance, na.rm = TRUE)

    if (failed) {
        msg <- glue::glue(
            "Some {{.arg {arg_name}}} values are greater than {{.field 1}}."
        )
    } else {
        msg <- glue::glue(
            "All {{.arg {arg_name}}} values are less than or equal to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "vec_gt1",
        passed = !failed,
        message = msg
    )
}


# Values not less than 0 -------------------------------------------------
validate_vec_lt0 <- function(
    x,
    arg_name = c("hyp_constraint", "hyp_weight")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- all(x >= 0, na.rm = TRUE)

    if (passed) {
        msg <- glue::glue(
            "All {{.arg {arg_name}}} values are greater than or equal to \\
            {{.field 0}}."
        )
    } else {
        msg <- glue::glue(
            "Some {{.arg {arg_name}}} values are less than {{.field 0}}."
        )
    }

    check_result_tibble(
        check = "vec_lt0",
        passed = passed,
        message = msg
    )
}


# Validate the vector sum ------------------------------------------------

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

    if (passed) {
        msg <- glue::glue(
            "The sum of {{.arg {arg_name}}} is {{.field {compare_to}}}."
        )
    } else {
        msg <- glue::glue(
            "The sum of {{.arg {arg_name}}} is not {{.field {compare_to}}}."
        )
    }

    check_result_tibble(
        check = "hyp_weight_sum",
        passed = passed,
        message = msg
    )
}
