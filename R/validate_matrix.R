#' Generic matrix validation functions
#'
#' A family of validators for a numeric matrix (e.g. `trans_constraint` or
#' `trans_matrix`), returning a `validation_status` tibble. Most validators
#' return a 1-row tibble, with `validate_matrix_row_sum()` being the exception
#' (as it returns a tibble with one row per matrix row + an aggregation row per
#' check type - complete or incomplete row sum check):
#'   * `validate_matrix_square()`: checks the matrix is square.
#'   * `validate_matrix_dims()`: checks the matrix has the expected dimensions.
#'   * `validate_matrix_diagonal()`: checks all values on the matrix diagonal
#'   are 0.
#'   * `validate_matrix_complete()`: checks the matrix does not contain any
#'   missing values.
#'   * `validate_matrix_upper_bound()`: checks no value exceeds an
#'   `upper_bound_value`, within `tolerance`.
#'   * `validate_matrix_non_negative()`: checks all values are greater than or
#'   equal to `0`.
#'   * `validate_matrix_row_sum()`: checks the row sums are 1, within tolerance,
#'   for complete rows, and less than 1 for incomplete ones.
#'
#' @param x A numeric matrix.
#' @param arg_name The name of the argument being validated, used in the
#'   returned message.
#'
#' @returns A tibble with `check`, `passed`, and `message` columns.
#' @name validate_matrix
#' @noRd
#' @include validate_vec.R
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

    validation_status(
        check = "validate_square",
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

    msg_pass <- cli::format_inline(
        "{.arg {arg_name}} has {.field {m}} rows and {.field {m}} columns."
    )

    msg_fail <- cli::format_inline(
        "{.arg {arg_name}} must have {.field {m}} rows and {.field {m}} \\
        columns. It has {cli::col_red(matrix_dims[1])} rows and \\
        {cli::col_red(matrix_dims[2])} columns.",
        keep_whitespace = FALSE
    )

    validation_status(
        check = "validate_dims",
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

    msg_pass <- cli::format_inline(
        "All values on the {.arg {arg_name}} diagonal are {.field 0}."
    )

    msg_fail <- cli::format_inline(
        "One or more values on the {.arg {arg_name}} diagonal are not \\
        {.field 0}.",
        keep_whitespace = FALSE
    )

    validation_status(
        check = "validate_diagonal",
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

    validation_status(
        check = "validate_complete",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}


# Matrix values are not greater than 1 -----------------------------------
validate_matrix_upper_bound <- function(
    x,
    upper_bound_value = 1,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)
    matrix_rows <- pull_rows(x)

    check_results_df <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            validate_vec_upper_bound(
                x,
                upper_bound_value = upper_bound_value,
                arg_name = arg_name,
                tolerance = tolerance,
                row_num = idx
            )
        }
    ) |>
        dplyr::bind_rows(.id = "id")

    process_upper_bound_results(
        check_results_df,
        upper_bound_value = upper_bound_value,
        arg_name = arg_name
    )
}
# Matrix values are not less than 0 --------------------------------------
validate_matrix_non_negative <- function(
    x,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    )
) {
    arg_name <- rlang::arg_match(arg_name)
    matrix_rows <- pull_rows(x)

    check_results_df <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            validate_vec_non_negative(
                x,
                arg_name = arg_name,
                row_num = idx
            )
        }
    ) |>
        dplyr::bind_rows(.id = "id")

    process_non_negative_results(
        check_results_df,
        arg_name = arg_name
    )
}
# Matrix row sums -------------------------------------------------------

validate_matrix_row_sum <- function(
    x,
    compare_to = 1,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps)
) {
    arg_name <- rlang::arg_match(arg_name)

    matrix_rows <- pull_rows(x)

    check_results_df <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            validate_vec_sum(
                x,
                compare_to = compare_to,
                arg_name = arg_name,
                tolerance = tolerance,
                row_num = idx
            )
        }
    ) |>
        dplyr::bind_rows(.id = "id")

    process_row_sum_results(
        check_results_df,
        compare_to = compare_to,
        arg_name = arg_name
    )
}
