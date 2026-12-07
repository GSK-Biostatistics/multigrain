# validate_matrix_square -------------------------------------------------
test_that("validate_matrix_square() works", {
    # a square matrix passes the validation
    expect_validation_pass(
        validate_matrix_square(
            matrix(0, nrow = 3, ncol = 3)
        )
    )

    # while a non-square one does not
    expect_validation_fail(
        validate_matrix_square(
            matrix(0, nrow = 3, ncol = 2)
        )
    )
})

test_that("validate_matrix_square() handles a single row or column", {
    expect_validation_pass(
        validate_matrix_square(
            matrix(0, nrow = 1, ncol = 1)
        )
    )
})


# validate_matrix_diagonal -----------------------------------------------

test_that("validate_matrix_diagonal() works ", {
    # passes with diag value 0
    expect_validation_pass(
        validate_matrix_diagonal(
            matrix(0, nrow = 3, ncol = 3)
        )
    )

    # fails when any diag values are not 0
    expect_validation_fail(
        validate_matrix_diagonal(
            matrix(
                c(
                    0,   0,   1,
                    0.5, 0, 0.5,
                    0.9, 0, 0.1
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_matrix"
        )
    )
})

test_that("validate_matrix_diagonal() with NAs on the diagonal fails", {
    expect_validation_fail(
        validate_matrix_diagonal(
            matrix(
                c(
                    0, 0, 0,
                    0, 0, 0,
                    0, 0, NA
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )
})


# validate_matrix_dims ---------------------------------------------------

test_that("validate_matrix_dims works", {
    mg <- matrix(
        c(
            0, 0, 1,
            0.5, 0, 0.5,
            0.9, 0.1, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    expect_validation_pass(
        validate_matrix_dims(
            mg,
            m = 3,
            arg_name = "trans_matrix"
        )
    )

    expect_validation_fail(
        validate_matrix_dims(
            mg,
            m = 4,
            arg_name = "trans_matrix"
        )
    )
})


# validate_matrix_complete -----------------------------------------------
test_that("validate_matrix_complete works", {
    expect_validation_pass(
        validate_matrix_complete(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )

    expect_validation_fail(
        validate_matrix_complete(
            matrix(
                c(
                    0, NA, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )
})


# validate_matrix_upper_bound ----------------------------------------------------

test_that("validate_matrix_upper_bound works", {
    expect_validation_pass(
        validate_matrix_upper_bound(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_constraint"
        )
    )

    expect_validation_fail(
        validate_matrix_upper_bound(
            matrix(
                c(
                    0, 0, 1.1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_constraint"
        )
    )
})

test_that("validate_matrix_upper_bound passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_matrix_complete()`

    expect_validation_pass(
        validate_matrix_upper_bound(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, NA,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_constraint"
        )
    )
})


test_that("validate_matrix_upper_bound with tolerance", {
    mg <- matrix(
        c(
            0, 0, 1.0001,
            0.5, 0, 0.5,
            0.9, 0.1, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    # fails with the default tolerance
    expect_validation_fail(
        validate_matrix_upper_bound(
            mg,
            arg_name = "trans_constraint"
        )
    )

    # passes with more permissive tolerance
    expect_validation_pass(
        validate_matrix_upper_bound(
            mg,
            tolerance = 0.0001,
            arg_name = "trans_constraint"
        )
    )
})


# validate_matrix_non_negative -------------------------------------------

test_that("validate_matrix_non_negative works", {
    expect_validation_pass(
        validate_matrix_non_negative(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_constraint"
        )
    )

    expect_validation_fail(
        validate_matrix_non_negative(
            matrix(
                c(
                    0, -0.1, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_constraint"
        )
    )
})

test_that("validate_matrix_non_negative passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_matrix_complete()`
    expect_validation_pass(
        validate_matrix_non_negative(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, NA,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_constraint"
        )
    )
})


# validate_matrix_complete_row_sum -----------------------------------------------

test_that("validate_matrix_complete_row_sum passes", {
    mg <- matrix(
        c(
            0, 0, 1,
            0.5, 0, 0.5,
            0.9, 0.1, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    result <- validate_matrix_complete_row_sum(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_constraint} rows sum up to {.field 1}."
    )
})

test_that("validate_matrix_complete_row_sum fails", {
    mg <- matrix(
        c(
            0, 0, 1,
            0.5, 0, 0.5,
            0.9, 0.2, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    result <- validate_matrix_complete_row_sum(mg, arg_name = "trans_matrix")

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_matrix_complete_row_sum with tolerance", {
    mg <- matrix(
        c(
            0, 0.0001, 1,
            0.5, 0, 0.5,
            0.9, 0.1, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    # fails with the default tolerance
    result <- validate_matrix_complete_row_sum(mg, arg_name = "trans_matrix")

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    result <- validate_matrix_complete_row_sum(mg, tolerance = 0.0001)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_constraint} rows sum up to {.field 1}."
    )
})
