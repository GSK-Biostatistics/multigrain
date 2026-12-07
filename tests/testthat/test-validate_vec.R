# validate_vec_complete --------------------------------------------------

test_that("validate_vec_complete passes", {
    result <- validate_vec_complete(c(0, 0, 0))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_constraint} does not contain missing values."
    )
})

test_that("validate_vec_complete fails", {
    result <- validate_vec_complete(c(0, 0, 0, NA))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_constraint} contains missing values."
    )
})


# validate_vec_upper_bound -----------------------------------------------

test_that("validate_vec_upper_bound passes", {
    result <- validate_vec_upper_bound(c(0, 0, 0))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_constraint} values are less than or equal to {.field 1}."
    )
})

test_that("validate_vec_upper_bound fails", {
    result <- validate_vec_upper_bound(c(0, 0, 1.1))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_constraint} values are greater than {.field 1}."
    )
})

test_that("validate_vec_upper_bound with NAs passes", {
    # NAs are out-of-scope here
    # they should be delegated to `validate_vec_complete()`
    result <- validate_vec_upper_bound(c(0, 0, 0, NA))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_constraint} values are less than or equal to {.field 1}."
    )
})

test_that("validate_vec_upper_bound with tolerance", {
    # fails when using the default tolerance
    result <- validate_vec_upper_bound(c(0, 0, 1.0001))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_constraint} values are greater than {.field 1}."
    )

    # passes when we allow it to be more permissive
    result <- validate_vec_upper_bound(
        c(0, 0, 1.0001),
        tolerance = 0.001
    )

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_constraint} values are less than or equal to {.field 1}."
    )
})


# validate_vec_non_negative ----------------------------------------------

test_that("validate_vec_non_negative passes", {
    result <- validate_vec_non_negative(
        c(0, 0, 0),
        arg_name = "hyp_weight"
    )

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_weight} values are greater than or equal to {.field 0}."
    )
})

test_that("validate_vec_non_negative passes with NAs", {
    # NAs are out-of-scope here
    # they should be handled with `validate_vec_complete()`
    result <- validate_vec_non_negative(
        c(0, 0, 0, NA),
        arg_name = "hyp_weight"
    )

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_weight} values are greater than or equal to {.field 0}."
    )
})

test_that("validate_vec_non_negative fails", {
    result <- validate_vec_non_negative(c(0, 0, -0.1))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_constraint} values are less than {.field 0}."
    )
})


# validate_vec_complete_sum ----------------------------------------------
test_that("validate_vec_complete_sum passes", {
    result <- validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0.1))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is {.field 1}."
    )
})

test_that("validate_vec_complete_sum fails", {
    result <- validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is not {.field 1}."
    )
})

test_that("validate_vec_complete_sum with tolerance", {
    # fails with the default tolerance
    result <- validate_vec_complete_sum(c(0.0001, 0.2, 0.3, 0.4, 0.1))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is not {.field 1}."
    )

    # passes with more permissive tolerance
    result <- validate_vec_complete_sum(
        c(0.0001, 0.2, 0.3, 0.4, 0.1),
        tolerance = 0.0001
    )

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is {.field 1}."
    )
})
