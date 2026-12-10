#' Derive the expected `check` identifier from a `check_vec_*()` call
#'
#' e.g. `validate_vec_complete(x)` -> `"vec_complete"`.
#' @noRd
derive_check_from_quo <- function(quo) {
    fn_name <- rlang::call_name(quo)
    sub("^validate_", "", fn_name)
}

expect_validation_status <- function(expr, status, check = NULL) {
    quo <- rlang::enquo(expr)

    if (is.null(check)) {
        check <- derive_check_from_quo(quo)
    }

    result <- rlang::eval_tidy(quo)

    testthat::expect_s3_class(result, c("validation_status", "tbl_df"))
    testthat::expect_identical(result$check, check)
    testthat::expect_identical(all_passed(result), status)

    expr_to_print <- rlang::quo_get_expr(quo)

    testthat::expect_snapshot({
        expr_to_print
        print_validation_status(result)
    })
}

expect_validation_pass <- function(expr, check = NULL) {
    expect_validation_status(
        expr = {{ expr }},
        status = TRUE,
        check = check
    )
}

expect_validation_fail <- function(expr, check = NULL) {
    expect_validation_status(
        expr = {{ expr }},
        status = FALSE,
        check = check
    )
}
