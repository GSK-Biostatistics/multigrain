#' Generic matrix validation functions
#'
#' A family of validators for a numeric matrix (e.g. `trans_constraint` or
#' `trans_matrix`), each returning a 1-row `check_result_tibble()` with a
#' `passed` flag and a `cli`-formatted message:
#'   * `validate_matrix_square()`: checks the matrix is square.
#'   * `validate_matrix_dims()`: checks the matrix has the expected dimensions.
#'   * `validate_matrix_diagonal()`: checks all values on the matrix diagonal
#'   are 0.
#'   * `validate_matrix_complete()`: checks the matrix does not contain any
#'   missing values.
#'   * `validate_matrix_upper_bound()`: checks no value exceeds an `upper_bound_value`,
#'   within `tolerance`.
#'   * `validate_matrix_lt0()`: checks all values are greater than or equal to
#'   `0`.
#'   * `validate_matrix_row_sums()`:
#'
#' @param x A numeric matrix.
#' @param arg_name The name of the argument being validated, used in the
#'   returned message.
#'
#' @returns A 1-row tibble with `check`, `passed`, and `message` columns.
#' @name validate_vec
#' @noRd
NULL

# Matrix is square  ------------------------------------------------------

validate_matrix_square <- function(
    x,
    arg_name = c("trans_constraint", "trans_matrix")
) {
    arg_name <- rlang::arg_match(arg_name)

    passed <- dim(x)[1] == dim(x)[2]

    msg_pass <- glue::glue("{{.arg {arg_name}}} is a square matrix.")

    msg_fail <- glue::glue("{{.arg {arg_name}}} is not a square matrix.")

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


# Matrix values are not greater than 1 -----------------------------------

validate_matrix_upper_bound <- function(
    x,
    upper_bound_value = 1,
    arg_name = c("trans_constraint", "trans_matrix"),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    # See the comment in `validate_vec_upper_bound()`: tolerance applies only
    # to the upper bound, not to the lower bound (`validate_matrix_lt0()`)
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
        check = "matrix_upper_bound",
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

validate_matrix_row_sums <- function(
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
        check = "matrix_row_sums",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}
