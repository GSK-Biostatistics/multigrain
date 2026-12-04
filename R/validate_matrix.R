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

    msg_fail <- glue::glue(
        "Some values on the {{.arg {arg_name}}} diagonal are not {{.field 0}}."
    )

    check_result_tibble(
        check = "matrix_diagonal",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}
