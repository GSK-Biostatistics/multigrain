expect_validation_status <- function(expr, status) {
    result <- expr

    testthat::expect_s3_class(result, "tbl_df")
    testthat::expect_identical(result$passed, status)

    testthat::expect_snapshot(
        cli::format_inline(
            result$message
        )
    )
}

expect_validation_pass <- function(expr) {
    expect_validation_status(
        expr = expr,
        status = TRUE
    )
}

expect_validation_fail <- function(expr) {
    expect_validation_status(
        expr = expr,
        status = FALSE
    )
}
