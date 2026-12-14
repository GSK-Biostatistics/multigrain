# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)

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


# validate_matrix_upper_bound --------------------------------------------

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
            )
        ),
        check = c(
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound"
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
            )
        ),
        check = c(
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound"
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
            )
        ),
        check = c(
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound"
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
        validate_matrix_upper_bound(mg),
        check = c(
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound"
        )
    )

    # passes with more permissive tolerance
    expect_validation_pass(
        validate_matrix_upper_bound(
            mg,
            tolerance = 0.0001
        ),
        check = c(
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound",
            "vec_upper_bound"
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
            )
        ),
        check = c(
            "vec_non_negative",
            "vec_non_negative",
            "vec_non_negative",
            "vec_non_negative"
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
            )
        ),
        check = c(
            "vec_non_negative",
            "vec_non_negative",
            "vec_non_negative",
            "vec_non_negative"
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
            )
        ),
        check = c(
            "vec_non_negative",
            "vec_non_negative",
            "vec_non_negative",
            "vec_non_negative"
        )
    )
})


# validate_matrix_row_sum ---------------------------------------

test_that("validate_matrix_row_sum works with complete rows", {
    # all checks pass
    expect_validation_pass(
        validate_matrix_row_sum(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        ),
        check = c(
            "vec_complete_sum", # aggregate row for complete rows sum check
            "vec_complete_sum", # for row 1
            "vec_complete_sum", # for row 2
            "vec_complete_sum" # for row 3
        )
    )

    expect_validation_fail(
        validate_matrix_row_sum(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, 0.5,
                    0.9, 0.2, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        ),
        check = c(
            "vec_complete_sum", # overall
            "vec_complete_sum", # row 1
            "vec_complete_sum", # row 2
            "vec_complete_sum" # row 3
        )
    )
})

test_that("validate_matrix_row_sum with tolerance", {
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
    expect_validation_fail(
        validate_matrix_row_sum(mg),
        check = c(
            "vec_complete_sum", # overall
            "vec_complete_sum", # row 1
            "vec_complete_sum", # row 2
            "vec_complete_sum" # row 3
        )
    )

    # passes with more permissive tolerance
    expect_validation_pass(
        validate_matrix_row_sum(
            mg,
            tolerance = 0.0001
        ),
        check = c(
            "vec_complete_sum", # overall
            "vec_complete_sum", # row 1
            "vec_complete_sum", # row 2
            "vec_complete_sum" # row 3
        )
    )
})


test_that("validate_matrix_row_sum works with incomplete rows", {
    expect_validation_pass(
        validate_matrix_row_sum(
            matrix(
                c(
                    0,   NA,  NA, 0.3,
                    0.5,  0, 0.4,  NA,
                    0.9, NA,   0,  NA,
                    0.6, NA,  NA,   0
                ),
                nrow = 4,
                byrow = TRUE
            )
        ),
        check = c(
            "vec_incomplete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum"
        )
    )

    expect_validation_fail(
        validate_matrix_row_sum(
            matrix(
                c(
                    0,   NA,  NA,   1, # this row fails - incomplete & sum is 1
                    0.5,  0, 0.4,  NA,
                    0.9, NA,   0,  NA,
                    0.6, NA,  NA,   0
                ),
                nrow = 4,
                byrow = TRUE
            )
        ),
        check = c(
            "vec_incomplete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum"
        )
    )
})

test_that("validate_matrix_row_sum with a mix of complete & incomplete rows", {
    # some rows fail and some pass validation
    mg <- matrix(
        c(
            0, 0.0001,   1,  0, # complete row - fails with default tolerance
            0.5,    0, 0.5,  0, # complete row - passes
            0.9,  0.1,   0, NA, # incomplete row - fails as it sums to 1
            NA,    NA, 0.5,  0  # incomplete row - passes as sum < 1
        ),
        nrow = 4,
        byrow = TRUE
    )

    expect_validation_fail(
        validate_matrix_row_sum(mg),
        check = c(
            "vec_complete_sum", # summary for complete rows
            "vec_complete_sum", # row 1
            "vec_complete_sum", # row 2
            "vec_incomplete_sum", # summary for incomplete rows
            "vec_incomplete_sum", # row 3
            "vec_incomplete_sum" # row 4
        )
    )

    mg <- matrix(
        c(
            0, 0.0001,   1,  0, # complete row - passes with relaxed tolerance
            0.5,    0, 0.5,  0, # complete row - passes
            0.9,  0.1,   0,  0, # complete row - passes as it sums to 1
            NA,    NA, 0.5,  0  # incomplete row - passes as sum < 1
        ),
        nrow = 4,
        byrow = TRUE
    )

    expect_validation_pass(
        validate_matrix_row_sum(
            mg,
            tolerance = 0.0001
        ),
        check = c(
            "vec_complete_sum", # summary for complete rows
            "vec_complete_sum", # row 1
            "vec_complete_sum", # row 2
            "vec_complete_sum", # row 3
            "vec_incomplete_sum", # summary for incomplete rows
            "vec_incomplete_sum" # row 4
        )
    )

    # all rows pass validation
    expect_validation_pass(
        validate_matrix_row_sum(
            matrix(
                c(
                    0,   0, 0.8,  NA,  NA,
                    0,   0, 0.4, 0.1, 0.5,
                    0, 0.4,   0, 0.6,   0,
                    0,   0,   0,   0,   1,
                    0,   0,  NA,  NA,   0
                ),
                nrow = 5,
                byrow = TRUE
            )
        ),
        check = c(
            "vec_incomplete_sum", # summary for incomplete rows
            "vec_incomplete_sum", # row 1
            "vec_incomplete_sum", # row 5
            "vec_complete_sum", # summary for complete rows
            "vec_complete_sum", # row 2
            "vec_complete_sum", # row 3
            "vec_complete_sum" # row 4
        )
    )

    # all rows fail
})
