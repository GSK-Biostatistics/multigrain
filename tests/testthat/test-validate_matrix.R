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


# validate_matrix_diagonal -----------------------------------------------

test_that("validate_matrix_diagonal() passes with diag value 0", {
    result <- validate_matrix_diagonal(matrix(0, nrow = 3, ncol = 3))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_constraint} diagonal are {.field 0}."
    )
})

test_that("validate_matrix_diagonal() fails when any diag values not 0", {
    mg <- matrix(
            c(
                0,   0,   1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )

    result <- validate_matrix_diagonal(
        mg,
        arg_name = "trans_matrix"
    )

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )

    result <- validate_matrix_diagonal(
        mg,
        arg_name = "trans_matrix"
    )

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})
