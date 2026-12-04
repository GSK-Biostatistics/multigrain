# validate_matrix_square -------------------------------------------------
test_that("validate_matrix_square() passes for a square matrix", {
    result <- validate_matrix_square(matrix(0, nrow = 3, ncol = 3))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_constraint} is square."
    )
})

test_that("validate_matrix_square() fails for a non-square matrix", {
    result <- validate_matrix_square(matrix(0, nrow = 3, ncol = 2))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_constraint} is not square."
    )
})

test_that("validate_matrix_square() handles a single row or column", {
    result <- validate_matrix_square(matrix(0, nrow = 1, ncol = 1))

    expect_true(result$passed)
})
