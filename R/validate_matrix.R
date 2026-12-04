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

    passed <- !anyNA(x)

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
