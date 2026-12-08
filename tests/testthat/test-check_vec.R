# check_vec_complete --------------------------------------------------

test_that("check_vec_complete works", {
    expect_check_pass(
        check_vec_complete(
            c(0, 0, 0)
        )
    )

    expect_check_fail(
        check_vec_complete(
            c(0, 0, 0, NA)
        )
    )
})


# check_vec_upper_bound -----------------------------------------------

test_that("check_vec_upper_bound works", {
    expect_check_pass(
        check_vec_upper_bound(
            c(0, 0, 0)
        )
    )

    expect_check_fail(
        check_vec_upper_bound(
            c(0, 0, 1.1)
        )
    )
})

test_that("check_vec_upper_bound with NAs", {
    # NAs are out-of-scope here
    # they should be delegated to `check_vec_complete()`
    expect_check_pass(
        check_vec_upper_bound(
            c(0, 0, 0, NA)
        )
    )
})

test_that("check_vec_upper_bound with tolerance", {
    # fails when using the default tolerance
    expect_check_fail(
        check_vec_upper_bound(
            c(0, 0, 1.0001)
        )
    )

    # passes when we allow it to be more permissive
    expect_check_pass(
        check_vec_upper_bound(
            c(0, 0, 1.0001),
            tolerance = 0.001
        )
    )
})


# check_vec_non_negative ----------------------------------------------

test_that("check_vec_non_negative works", {
    expect_check_pass(
        check_vec_non_negative(
            c(0, 0, 0),
            arg_name = "hyp_weight"
        )
    )

    expect_check_fail(
        check_vec_non_negative(
            c(0, 0, -0.1)
        )
    )
})

test_that("check_vec_non_negative with NAs", {
    # NAs are out-of-scope here
    # they should be handled with `check_vec_complete()`

    expect_check_pass(
        check_vec_non_negative(
            c(0, 0, 0, NA),
            arg_name = "hyp_weight"
        )
    )
})


# check_vec_complete_sum ----------------------------------------------
test_that("check_vec_complete_sum works", {
    expect_check_pass(
        check_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0.1)
        )
    )

    expect_check_fail(
        check_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0)
        )
    )
})

test_that("check_vec_complete_sum with tolerance", {
    # fails with the default tolerance
    expect_check_fail(
        check_vec_complete_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1)
        )
    )

    # passes with more permissive tolerance
    expect_check_pass(
        check_vec_complete_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            tolerance = 0.0001
        )
    )
})

test_that("check_vec_complete_sum with a matrix row", {
    expect_check_pass(
        check_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        )
    )

    expect_check_fail(
        check_vec_complete_sum(
            c(0, 0.2, 0.3, 0.4, 0),
            arg_name = "trans_matrix"
        )
    )
})

# check_vec_incomplete_sum --------------------------------------------

test_that("check_vec_incomplete_sum works", {
    expect_check_pass(
        check_vec_incomplete_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA)
        )
    )

    expect_check_fail(
        check_vec_incomplete_sum(
            c(0, 0.2, 0.3, 0.4, NA, 0.1)
        )
    )
})

test_that("check_vec_incomplete_sum with a matrix row", {
    expect_check_pass(
        check_vec_incomplete_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA),
            arg_name = "trans_matrix"
        )
    )

    expect_check_fail(
        check_vec_incomplete_sum(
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

test_that("vec_sum dispatches to the correct function", {
    expect_check_pass(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0.1)
        ),
        check = "vec_complete_sum"
    )

    expect_check_fail(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0)
        ),
        check = "vec_complete_sum"
    )

    # fails with the default tolerance
    expect_check_fail(
        check_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1)
        ),
        check = "vec_complete_sum"
    )

    # passes with more permissive tolerance
    expect_check_pass(
        check_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            tolerance = 0.0001
        ),
        check = "vec_complete_sum"
    )

    expect_check_pass(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA)
        ),
        check = "vec_incomplete_sum"
    )

    expect_check_fail(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, NA, 0.1)
        ),
        check = "vec_incomplete_sum"
    )
})


test_that("vec_sum with matrix row", {
    expect_check_pass(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        ),
        check = "vec_complete_sum"
    )

    expect_check_fail(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0),
            arg_name = "trans_matrix"
        ),
        check = "vec_complete_sum"
    )

    # fails with the default tolerance
    expect_check_fail(
        check_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            arg_name = "trans_matrix"
        ),
        check = "vec_complete_sum"
    )

    # passes with more permissive tolerance
    expect_check_pass(
        check_vec_sum(
            c(0.0001, 0.2, 0.3, 0.4, 0.1),
            tolerance = 0.0001,
            arg_name = "trans_matrix"
        ),
        check = "vec_complete_sum"
    )

    expect_check_pass(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, 0, NA, NA),
            arg_name = "trans_matrix"
        ),
        check = "vec_incomplete_sum"
    )

    expect_check_fail(
        check_vec_sum(
            c(0, 0.2, 0.3, 0.4, NA, 0.1),
            arg_name = "trans_matrix"
        ),
        check = "vec_incomplete_sum"
    )
})
