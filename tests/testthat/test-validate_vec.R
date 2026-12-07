test_that("vec_is_complete", {
    expect_false(vec_is_complete(NULL))
    expect_true(vec_is_complete(1:4))
    expect_false(vec_is_complete(c(0, 1, 2, NA)))
})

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


# validate_vec_gt1 -------------------------------------------------------

test_that("validate_vec_gt1 passes", {
    result <- validate_vec_gt1(c(0, 0, 0))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_constraint} values are less than or equal to {.field 1}."
    )
})

test_that("validate_vec_gt1 fails", {
    result <- validate_vec_gt1(c(0, 0, 1.1))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_constraint} values are greater than {.field 1}."
    )
})

test_that("validate_vec_gt1 with NAs passes", {
    # NAs are out-of-scope here
    # they should be delegated to `validate_vec_complete()`
    result <- validate_vec_gt1(c(0, 0, 0, NA))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_constraint} values are less than or equal to {.field 1}."
    )
})

test_that("validate_vec_gt1 with tolerance", {
    # fails when using the default tolerance
    result <- validate_vec_gt1(c(0, 0, 1.0001))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_constraint} values are greater than {.field 1}."
    )

    # passes when we allow it to be more permissive
    result <- validate_vec_gt1(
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


# validate_vec_lt0 -------------------------------------------------------

test_that("validate_vec_lt0 passes", {
    result <- validate_vec_lt0(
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

test_that("validate_vec_lt0 passes with NAs", {
    # NAs are out-of-scope here
    # they should be handled with `validate_vec_complete()`
    result <- validate_vec_lt0(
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

test_that("validate_vec_lt0 fails", {
    result <- validate_vec_lt0(c(0, 0, -0.1))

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


# validate_vec_na_num ----------------------------------------------------

test_that("validate_vec_na_num() passes", {
    # at least 2 NAs in hyp_constraints
    result <- validate_vec_na_num(c(NA, NA, 0, 0, 0))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_constraint} is defined for optimising 2 weights."
    )

    # no NAs not flagged
    result <- validate_vec_na_num(c(0.1, 0, 0, 0.2, 0.7))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_constraint} is defined for optimising 0 weights."
    )
})

test_that("validate_vec_na_num() fails", {
    # a single NA value is flagged
    result <- validate_vec_na_num(c(NA, 0, 0, 0.2, 0.7))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_constraint} cannot have a single optimisable (i.e. {.code NA}) value."
    )
})


# validate_vec_incomplete_sum --------------------------------------------

test_that("validate_vec_incomplete_sum passes", {
    result <- validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, NA))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is less than {.field 1}."
    )
})

test_that("validate_vec_incomplete_sum fails", {
    result <- validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, 0.1, NA, NA))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is equal to or greater than {.field 1}."
    )
})

test_that("validate_vec_incomplete_sum with tolerance", {
    # fails with the default tolerance
    result <- validate_vec_incomplete_sum(c(0.0001, 0.2, 0.3, 0.4, 0.1, NA, NA))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is equal to or greater than {.field 1}."
    )

    skip(
        "we cannot produce a scenario in which this passes with more permissive tolerance"
    )
    result <- validate_vec_incomplete_sum(
        c(0.0001, 0.2, 0.3, 0.4, 0.1, NA, NA),
        tolerance = 0.00001
    )

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_constraint} is less than {.field 1}."
    )
})


# validate_vec_sum -------------------------------------------------------
test_that("validate_vec_sum works with both complete and incomplete vectors", {
    vec1 <- c(0, 0.8, 0.1, 0, 0)
    result1 <- validate_vec_sum(vec1)

    expect_false(result1$passed)
    expect_identical(
        result1$message,
        "The sum of {.arg hyp_constraint} is not {.field 1}."
    )

    vec2 <- c(NA, 0, 0, NA, 0)
    result2 <- validate_vec_sum(vec2)

    expect_true(result2$passed)
    expect_identical(
        result2$message,
        "The sum of {.arg hyp_constraint} is less than {.field 1}."
    )

    # the sum of a complete vector must be 1
    vec3 <- c(0, 0.9, 0, 0.2, 0)
    result3 <- validate_vec_sum(vec3)

    expect_false(result3$passed)
    expect_identical(
        result3$message,
        "The sum of {.arg hyp_constraint} is not {.field 1}."
    )

    # the sum of an incomplete vector must be less than 1
    vec4 <- c(1, 0, NA, 0, 0)
    result4 <- validate_vec_sum(vec4)

    expect_false(result4$passed)
    expect_identical(
        result4$message,
        "The sum of {.arg hyp_constraint} is equal to or greater than {.field 1}."
    )
})
