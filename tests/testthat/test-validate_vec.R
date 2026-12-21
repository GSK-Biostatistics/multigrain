# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)

# validate_vec_complete --------------------------------------------------

test_that("validate_vec_complete works", {
    expect_validation_pass(
        validate_vec_complete(
            c(0, 0, 0)
        )
    )

    expect_validation_fail(
        validate_vec_complete(
            c(0, 0, 0, NA)
        )
    )
})


# validate_vec_upper_bound -----------------------------------------------

test_that("validate_vec_upper_bound works", {
    expect_validation_pass(
        validate_vec_upper_bound(
            c(0, 0, 0)
        )
    )

    expect_validation_fail(
        validate_vec_upper_bound(
            c(0, 0, 1.1)
        )
    )
})

test_that("validate_vec_upper_bound with NAs", {
    # NAs are out-of-scope here
    # they should be delegated to `validate_vec_complete()`
    expect_validation_pass(
        validate_vec_upper_bound(
            c(0, 0, 0, NA)
        )
    )
})

test_that("validate_vec_upper_bound with tolerance", {
    # fails when using the default tolerance
    expect_validation_fail(
        validate_vec_upper_bound(
            c(0, 0, 1.0001)
        )
    )

    # passes with a more permissive tolerance
    expect_validation_pass(
        validate_vec_upper_bound(
            c(0, 0, 1.0001),
            tolerance = 0.001
        )
    )
})

test_that("validate_vec_upper_bound with a matrix row", {
    expect_validation_pass(
        validate_vec_upper_bound(
            c(0, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        )
    )

    expect_validation_fail(
        validate_vec_upper_bound(
            c(0, 0.2, 0.3, 0.4, 1.0001),
            arg_name = "trans_matrix"
        )
    )
})


# validate_vec_non_negative ----------------------------------------------

test_that("validate_vec_non_negative works", {
    expect_validation_pass(
        validate_vec_non_negative(
            c(0, 0, 0),
            arg_name = "hyp_weight"
        )
    )

    expect_validation_fail(
        validate_vec_non_negative(
            c(0, 0, -0.1)
        )
    )
})

test_that("validate_vec_non_negative with NAs", {
    # NAs are out-of-scope here
    # they should be handled with `validate_vec_complete()`

    expect_validation_pass(
        validate_vec_non_negative(
            c(0, 0, 0, NA),
            arg_name = "hyp_weight"
        )
    )
})

test_that("validate_vec_non_negative with a matrix row", {
    expect_validation_pass(
        validate_vec_non_negative(
            c(0, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        )
    )

    expect_validation_fail(
        validate_vec_non_negative(
            c(0, 0, -0.1, -0.5),
            arg_name = "trans_matrix"
        )
    )
})

# validate_vec_complete_sum ----------------------------------------------
test_that("validate_vec_complete_sum works", {
    expect_validation_pass(
        validate_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0.1)
        )
    )

    expect_validation_fail(
        validate_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0)
        )
    )
})

test_that("validate_vec_complete_sum with tolerance", {
    # fails with the default tolerance
    expect_validation_fail(
        validate_vec_complete_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1)
        )
    )

    # passes with a more permissive tolerance
    expect_validation_pass(
        validate_vec_complete_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            tolerance = 0.0001
        )
    )
})

test_that("validate_vec_complete_sum with a matrix row", {
    expect_validation_pass(
        validate_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        )
    )

    expect_validation_fail(
        validate_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0),
            arg_name = "trans_matrix"
        )
    )
})

# validate_vec_incomplete_sum --------------------------------------------

test_that("validate_vec_incomplete_sum works", {
    expect_validation_pass(
        validate_vec_incomplete_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA)
        )
    )

    expect_validation_fail(
        validate_vec_incomplete_sum(
            c(0, 0.2, 0.3, 0.4, NA, 0.1)
        )
    )
})

test_that("validate_vec_incomplete_sum with a matrix row", {
    expect_validation_pass(
        validate_vec_incomplete_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA),
            arg_name = "trans_matrix"
        )
    )

    expect_validation_fail(
        validate_vec_incomplete_sum(
            c(0, 0.2, 0.3, 0.4, NA, 0.1),
            arg_name = "trans_matrix"
        )
    )
})

# vec_is_complete --------------------------------------------------------

test_that("vec_is_complete", {
    expect_true(vec_is_complete(c(0.1, 0.2, 0.3)))
    expect_false(vec_is_complete(c(0.1, 0.2, 0.3, NA)))
})


# vec_sum ----------------------------------------------------------------

test_that("validate_vec_sum dispatches to the correct function", {
    expect_validation_pass(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0.1)
        ),
        check = "validate_complete_sum"
    )

    expect_validation_fail(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0)
        ),
        check = "validate_complete_sum"
    )

    # fails with the default tolerance
    expect_validation_fail(
        validate_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1)
        ),
        check = "validate_complete_sum"
    )

    # passes with a more permissive tolerance
    expect_validation_pass(
        validate_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            tolerance = 0.0001
        ),
        check = "validate_complete_sum"
    )

    expect_validation_pass(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA)
        ),
        check = "validate_incomplete_sum"
    )

    expect_validation_fail(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, NA, 0.1)
        ),
        check = "validate_incomplete_sum"
    )
})

test_that("validate_vec_sum with matrix row", {
    expect_validation_pass(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        ),
        check = "validate_complete_sum"
    )

    expect_validation_fail(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0),
            arg_name = "trans_matrix"
        ),
        check = "validate_complete_sum"
    )

    # fails with the default tolerance
    expect_validation_fail(
        validate_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        ),
        check = "validate_complete_sum"
    )

    # passes with more permissive tolerance
    expect_validation_pass(
        validate_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            tolerance = 0.0001,
            arg_name = "trans_matrix"
        ),
        check = "validate_complete_sum"
    )

    expect_validation_pass(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA),
            arg_name = "trans_matrix"
        ),
        check = "validate_incomplete_sum"
    )

    expect_validation_fail(
        validate_vec_sum(
            c(0, 0.2, 0.3, 0.4, NA, 0.1),
            arg_name = "trans_matrix"
        ),
        check = "validate_incomplete_sum"
    )
})


# validate_vec_na_num ----------------------------------------------------

test_that("validate_vec_na_num works", {
    expect_validation_pass(
        validate_vec_na_num(
            c(0, 0, 0)
        )
    )

    expect_validation_pass(
        validate_vec_na_num(
            c(0, 0, 0, NA, NA)
        )
    )

    expect_validation_fail(
        validate_vec_na_num(
            c(0, 0, 0, NA)
        )
    )
})

test_that("validate_vec_na_num works with a matrix row", {
    expect_validation_pass(
        validate_vec_na_num(
            c(0, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_constraint"
        ),
        check = "validate_na_num"
    )

    expect_validation_pass(
        validate_vec_na_num(
            c(0, 0.2, 0.3, 0.4, 0.1, NA, NA),
            arg_name = "trans_constraint"
        ),
        check = "validate_na_num"
    )

    expect_validation_fail(
        validate_vec_na_num(
            c(0, 0.2, 0.3, 0.4, 0.1, NA),
            arg_name = "trans_constraint"
        ),
        check = "validate_na_num"
    )
})
