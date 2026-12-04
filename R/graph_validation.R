validate_multigrain_graph <- function(
    x,
    sum_to_one_constraint = TRUE,
    verbose = "silent",
    verbose = "silent",
    error_on_fail = TRUE,
    call = rlang::caller_env()
) {
    verbose <- rlang::arg_match(verbose, values = verbosity_levels)

    verbose <- rlang::arg_match(verbose, values = verbosity_levels)

    checks <- list(
        # hyp_weight_complete = validate_hyp_weight_complete(x),
        hyp_weight_complete = validate_vec_complete(x$hyp_weight),
        hyp_weight_gt1 = validate_hyp_weight_gt1(x),
        hyp_weight_lt0 = validate_hyp_weight_lt0(x),
        hyp_weight_sum = validate_hyp_weight_sum(x),
        trans_matrix_square = validate_trans_matrix_square(x),
        trans_matrix_consistency = validate_tm_consistency(x),
        trans_matrix_diagonal = validate_trans_matrix_diagonal(x),
        trans_matrix_complete = validate_trans_matrix_complete(x),
        trans_matrix_gt1 = validate_trans_matrix_gt1(x),
        trans_matrix_lt0 = validate_trans_matrix_lt0(x)
    )

    if (sum_to_one_constraint) {
        checks <- purrr::list_assign(
            checks,
            trans_matrix_row_sums = validate_trans_matrix_row_sums(x)
        )
    }

    status <- purrr::list_rbind(checks)
    attr(x, "validation_status") <- status

    valid_graph <- all(status$passed)
    attr(x, "valid") <- valid_graph

    if (verbose == "detail") {
        print_validation_status(status)
    }

    if (error_on_fail && !valid_graph) {
        failed_messages <- status |>
            dplyr::filter(!.data$passed) |>
            dplyr::pull(message)

        cli::cli_abort(
            c(
                "The supplied {.arg hyp_weight} and {.arg trans_matrix} do \\
                not build a valid graph.",
                rlang::set_names(failed_messages, "x")
            ),
            call = call
        )
    }

    x
}

is_valid_multigrain_graph <- function(x) {
    check_multigrain_graph(x)

    isTRUE(attr(x, "valid"))
}


# hyp_weight validation --------------------------------------------------

validate_hyp_weight_gt1 <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    # `tolerance` only applies to the upper bound (comparisons to 1): values
    # a hair above 1 are floating-point noise around an expected equality.
    # The lower bound (>= 0, see `validate_hyp_weight_lt0()`) is a hard
    # constraint with no equivalent "expected equality" to be tolerant of,
    # so negative values are never accepted regardless of tolerance.
    failed <- any(hw - 1 > tolerance, na.rm = TRUE)

    if (failed) {
        msg <- "Some {.arg hyp_weight} values are greater than {.field 1}."
    } else {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are less than or equal to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "hyp_weight_gt1",
        passed = !failed,
        message = msg
    )
}

validate_hyp_weight_lt0 <- function(x) {
    hw <- x$hyp_weight

    passed <- all(hw >= 0, na.rm = TRUE)

    if (passed) {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are greater than or equal to \\
            {{.field 0}}."
        )
    } else {
        msg <- "Some {.arg hyp_weight} values are less than {.field 0}."
    }

    check_result_tibble(
        check = "hyp_weight_lt0",
        passed = passed,
        message = msg
    )
}


validate_hyp_weight_sum <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    hw_sum <- sum(hw)
    passed <- isTRUE(check_equal(hw_sum, 1, tolerance))

    if (passed) {
        msg <- "The sum of {.arg hyp_weight} is {.field 1}."
    } else {
        msg <- "The sum of {.arg hyp_weight} is not {.field 1}."
    }

    check_result_tibble(
        check = "hyp_weight_sum",
        passed = passed,
        message = msg
    )
}

# hyp_weight validation --------------------------------------------------
validate_hyp_weight_complete <- function(x) {
    hw <- x$hyp_weight

    passed <- !anyNA(hw)
    if (passed) {
        msg <- "{.arg hyp_weight} does not contain missing values."
    } else {
        msg <- "{.arg hyp_weight} contains missing values."
    }

    check_result_tibble(
        check = "hyp_weight_complete",
        passed = passed,
        message = msg
    )
}

validate_hyp_weight_gt1 <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    # `tolerance` only applies to the upper bound (comparisons to 1): values
    # a hair above 1 are floating-point noise around an expected equality.
    # The lower bound (>= 0, see `validate_hyp_weight_lt0()`) is a hard
    # constraint with no equivalent "expected equality" to be tolerant of,
    # so negative values are never accepted regardless of tolerance.
    failed <- any(hw - 1 > tolerance, na.rm = TRUE)

    if (failed) {
        msg <- "Some {.arg hyp_weight} values are greater than {.field 1}."
    } else {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are less than or equal to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "hyp_weight_gt1",
        passed = !failed,
        message = msg
    )
}

validate_hyp_weight_lt0 <- function(x) {
    hw <- x$hyp_weight

    passed <- all(hw >= 0, na.rm = TRUE)

    if (passed) {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are greater than or equal to \\
            {{.field 0}}."
        )
    } else {
        msg <- "Some {.arg hyp_weight} values are less than {.field 0}."
    }

    check_result_tibble(
        check = "hyp_weight_lt0",
        passed = passed,
        message = msg
    )
}


validate_hyp_weight_sum <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    hw_sum <- sum(hw)
    passed <- isTRUE(check_equal(hw_sum, 1, tolerance))

    if (passed) {
        msg <- "The sum of {.arg hyp_weight} is {.field 1}."
    } else {
        msg <- "The sum of {.arg hyp_weight} is not {.field 1}."
    }

    check_result_tibble(
        check = "hyp_weight_sum",
        passed = passed,
        message = msg
    )
}

# hyp_weight validation --------------------------------------------------

validate_hyp_weight_gt1 <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    # `tolerance` only applies to the upper bound (comparisons to 1): values
    # a hair above 1 are floating-point noise around an expected equality.
    # The lower bound (>= 0, see `validate_hyp_weight_lt0()`) is a hard
    # constraint with no equivalent "expected equality" to be tolerant of,
    # so negative values are never accepted regardless of tolerance.
    failed <- any(hw - 1 > tolerance, na.rm = TRUE)

    if (failed) {
        msg <- "Some {.arg hyp_weight} values are greater than {.field 1}."
    } else {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are less than or equal to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "hyp_weight_gt1",
        passed = !failed,
        message = msg
    )
}

validate_hyp_weight_lt0 <- function(x) {
    hw <- x$hyp_weight

    passed <- all(hw >= 0, na.rm = TRUE)

    if (passed) {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are greater than or equal to \\
            {{.field 0}}."
        )
    } else {
        msg <- "Some {.arg hyp_weight} values are less than {.field 0}."
    }

    check_result_tibble(
        check = "hyp_weight_lt0",
        passed = passed,
        message = msg
    )
}


validate_hyp_weight_sum <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    hw_sum <- sum(hw)
    passed <- isTRUE(check_equal(hw_sum, 1, tolerance))

    if (passed) {
        msg <- "The sum of {.arg hyp_weight} is {.field 1}."
    } else {
        msg <- "The sum of {.arg hyp_weight} is not {.field 1}."
    }

    check_result_tibble(
        check = "hyp_weight_sum",
        passed = passed,
        message = msg
    )
}

# hyp_weight validation --------------------------------------------------
validate_hyp_weight_complete <- function(x) {
    hw <- x$hyp_weight

    passed <- !anyNA(hw)
    if (passed) {
        msg <- "{.arg hyp_weight} does not contain missing values."
    } else {
        msg <- "{.arg hyp_weight} contains missing values."
    }

    check_result_tibble(
        check = "hyp_weight_complete",
        passed = passed,
        message = msg
    )
}

validate_hyp_weight_gt1 <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    # `tolerance` only applies to the upper bound (comparisons to 1): values
    # a hair above 1 are floating-point noise around an expected equality.
    # The lower bound (>= 0, see `validate_hyp_weight_lt0()`) is a hard
    # constraint with no equivalent "expected equality" to be tolerant of,
    # so negative values are never accepted regardless of tolerance.
    failed <- any(hw - 1 > tolerance, na.rm = TRUE)

    if (failed) {
        msg <- "Some {.arg hyp_weight} values are greater than {.field 1}."
    } else {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are less than or equal to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "hyp_weight_gt1",
        passed = !failed,
        message = msg
    )
}

validate_hyp_weight_lt0 <- function(x) {
    hw <- x$hyp_weight

    passed <- all(hw >= 0, na.rm = TRUE)

    if (passed) {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are greater than or equal to \\
            {{.field 0}}."
        )
    } else {
        msg <- "Some {.arg hyp_weight} values are less than {.field 0}."
    }

    check_result_tibble(
        check = "hyp_weight_lt0",
        passed = passed,
        message = msg
    )
}


validate_hyp_weight_sum <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    hw_sum <- sum(hw)
    passed <- isTRUE(check_equal(hw_sum, 1, tolerance))

    if (passed) {
        msg <- "The sum of {.arg hyp_weight} is {.field 1}."
    } else {
        msg <- "The sum of {.arg hyp_weight} is not {.field 1}."
    }

    check_result_tibble(
        check = "hyp_weight_sum",
        passed = passed,
        message = msg
    )
}

# hyp_weight validation --------------------------------------------------
validate_hyp_weight_complete <- function(x) {
    hw <- x$hyp_weight

    passed <- !anyNA(hw)
    if (passed) {
        msg <- "{.arg hyp_weight} does not contain missing values."
    } else {
        msg <- "{.arg hyp_weight} contains missing values."
    }

    check_result_tibble(
        check = "hyp_weight_complete",
        passed = passed,
        message = msg
    )
}

validate_hyp_weight_gt1 <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    # `tolerance` only applies to the upper bound (comparisons to 1): values
    # a hair above 1 are floating-point noise around an expected equality.
    # The lower bound (>= 0, see `validate_hyp_weight_lt0()`) is a hard
    # constraint with no equivalent "expected equality" to be tolerant of,
    # so negative values are never accepted regardless of tolerance.
    failed <- any(hw - 1 > tolerance, na.rm = TRUE)

    if (failed) {
        msg <- "Some {.arg hyp_weight} values are greater than {.field 1}."
    } else {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are less than or equal to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "hyp_weight_gt1",
        passed = !failed,
        message = msg
    )
}

validate_hyp_weight_lt0 <- function(x) {
    hw <- x$hyp_weight

    passed <- all(hw >= 0, na.rm = TRUE)

    if (passed) {
        msg <- glue::glue(
            "All {{.arg hyp_weight}} values are greater than or equal to \\
            {{.field 0}}."
        )
    } else {
        msg <- "Some {.arg hyp_weight} values are less than {.field 0}."
    }

    check_result_tibble(
        check = "hyp_weight_lt0",
        passed = passed,
        message = msg
    )
}


validate_hyp_weight_sum <- function(x) {
    hw <- x$hyp_weight
    tolerance <- graph_get_tolerance(x)

    hw_sum <- sum(hw)
    passed <- isTRUE(check_equal(hw_sum, 1, tolerance))

    if (passed) {
        msg <- "The sum of {.arg hyp_weight} is {.field 1}."
    } else {
        msg <- "The sum of {.arg hyp_weight} is not {.field 1}."
    }

    check_result_tibble(
        check = "hyp_weight_sum",
        passed = passed,
        message = msg
    )
}

# trans-matrix validation ------------------------------------------------
validate_trans_matrix_square <- function(x) {
    trans_matrix <- x$trans_matrix

    passed <- dim(trans_matrix)[1] == dim(trans_matrix)[2]
    msg_pass <- "The {.arg trans_matrix} is square."
    msg_fail <- "The {.arg trans_matrix} is not square."

    check_result_tibble(
        check = "trans_matrix_square",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}

validate_trans_matrix_diagonal <- function(x) {
    trans_matrix <- x$trans_matrix

    diagonal <- diag(trans_matrix)
    passed <- !any(diagonal != 0)
    msg <- if (passed) {
        "All values on the `trans_matrix` diagonal are {.field 0}."
    } else {
        msg <- glue::glue(
            "Some values on the {{.arg trans_matrix}} diagonal are not \\
            {{.field 0}}."
        )
    }

    check_result_tibble(
        check = "trans_matrix_diagonal",
        passed = passed,
        message = msg
    )
}

validate_trans_matrix_complete <- function(x) {
    trans_matrix <- x$trans_matrix
    row_sums <- rowSums(trans_matrix)

    passed <- !anyNA(row_sums)
    if (passed) {
        msg <- "No {.arg trans_matrix} rows contain missing values."
    } else {
        msg <- "One or more {.arg trans_matrix} rows contain missing values."
    }

    check_result_tibble(
        check = "trans_matrix_complete",
        passed = passed,
        message = msg
    )
}

validate_trans_matrix_gt1 <- function(x) {
    tm <- x$trans_matrix
    tolerance <- graph_get_tolerance(x)

    # See the comment in `validate_hyp_weight_gt1()`: tolerance applies only
    # to the upper bound, not to the lower bound (`validate_trans_matrix_lt0()`)
    failed <- any(tm - 1 > tolerance, na.rm = TRUE)

    if (failed) {
        msg <- "Some {.arg trans_matrix} values are greater than {.field 1}."
    } else {
        msg <- glue::glue(
            "All {{.arg trans_matrix}} values are less than or equal to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "trans_matrix_gt1",
        passed = !failed,
        message = msg
    )
}

validate_trans_matrix_lt0 <- function(x) {
    tm <- x$trans_matrix

    passed <- all(tm >= 0, na.rm = TRUE)

    if (passed) {
        msg <- glue::glue(
            "All {{.arg trans_matrix}} values are greater than or equal to \\
            {{.field 0}}."
        )
    } else {
        msg <- "Some {.arg trans_matrix} values are less than {.field 0}."
    }

    check_result_tibble(
        check = "trans_matrix_lt0",
        passed = passed,
        message = msg
    )
}

validate_trans_matrix_row_sums <- function(x) {
    trans_matrix <- x$trans_matrix
    tolerance <- graph_get_tolerance(x)

    row_sums <- rowSums(trans_matrix)
    passed <- isTRUE(check_equal(row_sums, 1, tolerance))

    if (passed) {
        msg <- "All {.arg trans_matrix} rows sum up to {.field 1}."
    } else {
        msg <- glue::glue(
            "At least one {{.arg trans_matrix}} row does not sum up to \\
            {{.field 1}}."
        )
    }

    check_result_tibble(
        check = "trans_matrix_row_sums",
        passed = passed,
        message = msg
    )
}


# validate_tm_consistency ------------------------------------------------
validate_tm_consistency <- function(x) {
    tm <- x$trans_matrix
    m <- graph_get_m(x)
    tm_dims <- dim(tm)

    passed <- tm_dims[1] == m && tm_dims[2] == m

    if (passed) {
        msg <- glue::glue(
            "The {{.arg trans_matrix}} has {{.field {m}}} rows and \\
            {{.field {m}}} columns."
        )
    } else {
        msg <- glue::glue(
            "The {{.arg trans_matrix}} must have {{.field {m}}} rows and \\
            {{.field {m}}} columns. It has {cli::col_red(tm_dims[1])} rows \\
            and {cli::col_red(tm_dims[2])} columns."
        )
    }

    check_result_tibble(
        check = "trans_matrix_consistency",
        passed = passed,
        message = msg
    )
}
