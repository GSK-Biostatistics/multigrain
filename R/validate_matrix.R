# Matrix is square  ------------------------------------------------------

validate_matrix_square <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- dim(x)[1] == dim(x)[2]

    msg_pass <- glue::glue("The {{.arg {arg_name}}} is square.")
    msg_fail <- glue::glue("The {{.arg {arg_name}}} is not square.")

    check_result_tibble(
        check = "matrix_square",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}

# Matrix dimensions are consistent with m --------------------------------

validate_matrix_dims <- function(
    x,
    m,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)
    matrix_dims <- dim(x)
    passed <- matrix_dims[1] == m && matrix_dims[2] == m

    msg_pass <- glue::glue(
        "The {{.arg {arg_name}}} has {{.field {m}}} rows and \\
        {{.field {m}}} columns."
    )

    msg_fail <- glue::glue(
        "The {{.arg {arg_name}}} must have {{.field {m}}} rows and \\
        {{.field {m}}} columns. It has {cli::col_red(matrix_dims[1])} rows \\
        and {cli::col_red(matrix_dims[2])} columns."
    )

    check_result_tibble(
        check = "matrix_dims",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}

# Matrix diagonal is all 0s ----------------------------------------------

validate_matrix_diagonal <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)

    diagonal <- diag(x)
    passed <- all(diagonal == 0, na.rm = TRUE) && !anyNA(diagonal)

    msg_pass <- glue::glue(
        "All values on the {{.arg {arg_name}}} diagonal are {{.field 0}}."
    )

    # TODO use cli::col_blue instead of .field
    msg_fail <- glue::glue(
        "Some values on the {{.arg {arg_name}}} diagonal are not {{.field 0}}."
    )

    check_result_tibble(
        check = "matrix_diagonal",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Matrix is complete -----------------------------------------------------

validate_matrix_complete <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)

    row_sums <- rowSums(x)
    passed <- !anyNA(row_sums)

    msg_pass <- glue::glue(
        "No {{.arg {arg_name}}} rows contain missing values."
    )

    msg_fail <- glue::glue(
        "One or more {{.arg {arg_name}}} rows contain missing values."
    )

    check_result_tibble(
        check = "matrix_complete",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# TODO replace gt1 with upper-bound

# Matrix values are not greater than 1 -----------------------------------

validate_matrix_gt1 <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    # See the comment in `validate_vec_upper_bound()`: tolerance applies only
    # to the upper bound, not to the lower bound (`validate_matrix_lt0()`)
    failed <- any(x - 1 > tolerance, na.rm = TRUE)

    msg_fail <- glue::glue(
        "Some {{.arg {arg_name}}} values are greater than {{.field 1}}."
    )

    msg_pass <- glue::glue(
        "All {{.arg {arg_name}}} values are less than or equal to {{.field 1}}."
    )

    check_result_tibble(
        check = "matrix_gt1",
        passed = !failed,
        message = if (failed) msg_fail else msg_pass
    )
}

# TODO replace lt0 with lower-bound

# Matrix values are not less than 0 --------------------------------------

validate_matrix_lt0 <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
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
        check = "matrix_lt0",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Matrix rows sums -------------------------------------------------------

validate_matrix_complete_row_sums <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix"),
    compare_to = 1,
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    row_sums <- rowSums(x)
    passed <- isTRUE(
        check_equal(
            row_sums,
            compare_to = compare_to,
            tolerance = tolerance
        )
    )

    msg_pass <- glue::glue(
        "All {{.arg {arg_name}}} rows sum up to {{.field 1}}."
    )

    msg_fail <- glue::glue(
        "At least one {{.arg {arg_name}}} row does not sum up to {{.field 1}}."
    )

    check_result_tibble(
        check = "matrix_complete_row_sums",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}

# For incomplete matrices ------------------------------------------------
validate_matrix_incomplete_row_sums <- function(
    x,
    arg_name = "trans_constraint",
    compare_to = 1
) {
    row_complete <- vctrs::vec_detect_complete(x)
    # complete_rows <- which(row_complete)
    incomplete_rows <- which(!row_complete)

    row_sums <- rowSums(x, na.rm = TRUE)
    # sums_complete_rows <- row_sums[complete_rows]
    sums_incomplete_rows <- row_sums[incomplete_rows]

    valid_rows <- incomplete_rows[which(sums_incomplete_rows < compare_to)]
    invalid_rows <- incomplete_rows[which(sums_incomplete_rows >= compare_to)]
    passed <- rlang::is_empty(invalid_rows)

    # TODO figure out a way to still print the offending rows
    # TODO figure out a way to use the vector functions and contextualised their
    # messages
    # browser()
    # offending_incomplete_rows <- which(
    #     sums_incomplete_rows - 1 > tolerance
    # )

    msg_pass <- glue::glue(
        "No {{.emph incomplete}} {{.arg {arg_name}}} rows have a sum greater \\
        than {{.field {compare_to}}}."
    )

    msg_fail <- glue::glue(
        "At least one {{.emph incomplete}} {{.arg {arg_name}}} row has a sum \\
        greater than or equal to {{.field {compare_to}}}."
    )

    check_result_tibble(
        check = "matrix_incomplete_row_sums",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}
