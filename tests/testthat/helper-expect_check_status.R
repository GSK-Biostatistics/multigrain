#' Derive the expected `check` identifier from a `check_vec_*()` call
#'
#' e.g. `check_vec_complete(x)` -> `"vec_complete"`.
#' @noRd
derive_check_from_quo <- function(quo) {
    fn_name <- rlang::call_name(quo)
    sub("^check_", "", fn_name)
}

expect_check_status <- function(expr, status, check = NULL) {
    quo <- rlang::enquo(expr)

    if (is.null(check)) {
        check <- derive_check_from_quo(quo)
    }

    result <- rlang::eval_tidy(quo)

    testthat::expect_s3_class(result, "tbl_df")
    testthat::expect_identical(result$check, check)
    testthat::expect_identical(all(result$passed), status)

    expr_to_print <- rlang::quo_get_expr(quo)

    testthat::expect_snapshot({
        expr_to_print
        result
    })
}

expect_check_pass <- function(expr, check = NULL) {
    expect_check_status(
        expr = {{ expr }},
        status = TRUE,
        check = check
    )
}

expect_check_fail <- function(expr, check = NULL) {
    expect_check_status(
        expr = {{ expr }},
        status = FALSE,
        check = check
    )
}
