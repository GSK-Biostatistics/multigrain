#' Generic matrix validation functions
#'
#' A family of validators for a numeric matrix (e.g. `trans_constraint` or
#' `trans_matrix`), each returning a 1-row `check_result_tibble()` with a
#' `passed` flag and a `cli`-formatted message:
#'   * `check_matrix_square()`: checks the matrix is square.
#'   * `check_matrix_dims()`: checks the matrix has the expected dimensions.
#'   * `check_matrix_diagonal()`: checks all values on the matrix diagonal
#'   are 0.
#'   * `check_matrix_complete()`: checks the matrix does not contain any
#'   missing values.
#'   * `check_matrix_upper_bound()`: checks no value exceeds an
#'   `upper_bound_value`, within `tolerance`.
#'   * `check_matrix_non_negative()`: checks all values are greater than or
#'   equal to `0`.
#'   * `check_matrix_complete_row_sum()`: checks the sum of all compete rows
#'   is 1, within tolerance.
#'
#' @param x A numeric matrix.
#' @param arg_name The name of the argument being validated, used in the
#'   returned message.
#'
#' @returns A 1-row tibble with `check`, `passed`, and `message` columns.
#' @name check_matrix
#' @noRd
#' @include check_vec.R
NULL

# Matrix is square  ------------------------------------------------------

check_matrix_square <- function(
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

check_matrix_dims <- function(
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

check_matrix_diagonal <- function(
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

check_matrix_complete <- function(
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
check_matrix_upper_bound <- check_vec_upper_bound

# Matrix values are not less than 0 --------------------------------------
check_matrix_non_negative <- check_vec_non_negative

# Matrix rows sums -------------------------------------------------------

check_matrix_row_sum <- function(
    x,
    compare_to = 1,
    arg_name = c(
        "trans_constraint",
        "trans_matrix"
    ),
    tolerance = sqrt(.Machine$double.eps)
) {
    # * should pull the rows into separate vectors
    # * validate each row with the corresponding sum validation function
    # * aggregate results into a single statement / or two statements (one for complete and one for incomplete rows)
    # * print offending rows

    arg_name <- rlang::arg_match(arg_name)

    matrix_rows <- pull_rows(x)

    check_result <- purrr::imap(
        matrix_rows,
        \(x, idx) {
            check_vec_sum(
                x,
                compare_to = compare_to,
                arg_name = arg_name,
                tolerance = tolerance,
                row_num = idx
            )
        }
    )
    # browser()
    a <- check_result |>
        purrr::list_rbind()

    b <- a |>
        dplyr::group_by(check) |>
        dplyr::summarise(
            passed = all(passed)
        ) |>
        dplyr::ungroup() |>
        dplyr::mutate(
            complete = dplyr::if_else(
                check == "vec_complete_sum",
                TRUE,
                FALSE
            ),
            complete_string = dplyr::if_else(
                complete,
                "complete",
                "incomplete"
            ),
            status_string = dplyr::case_when(
                complete & passed ~ paste("are equal to", compare_to),
                complete & !passed ~ paste("are not equal to", compare_to),
                !complete & passed ~ paste("are less than", compare_to),
                !complete &
                    !passed ~ paste("as greater than or equal to", compare_to),
            ),
            msg = dplyr::if_else(
                passed,
                glue::glue(
                    "All {complete_string} rows sums {status_string}"
                ),
                glue::glue("Some {complete_string} rows sums {status_string}")
            ),
            message = as.character(msg)
        ) |>
        dplyr::select(check, passed, message)

    dplyr::bind_rows(a, b) |>
        dplyr::mutate(
            row_num = stringr::str_extract(message, "(?<=Row )\\d+"),
            # row_num = dplyr::if_else(is.na(row_num), "0", row_num)
            row_num = as.integer(row_num)
        ) |>
        dplyr::group_by(check) |>
        dplyr::mutate(
            group = min(row_num, na.rm = TRUE)
        ) |>
        dplyr::ungroup() |>
        dplyr::mutate(
            row_num = dplyr::if_else(is.na(row_num), 0, row_num)
        ) |>
        dplyr::arrange(group, row_num) |>
        dplyr::select(-row_num, -group)
}

check_matrix_complete_row_sum <- function(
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
        check = "matrix_complete_row_sum",
        passed = passed,
        message = if (passed) msg_pass else msg_fail
    )
}
