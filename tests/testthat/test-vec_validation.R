# validate_vec_complete --------------------------------------------------

test_that("validate_vec_complete passes", {
    result <- validate_vec_complete(c(0, 0, 0))

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_weight} does not contain missing values."
    )
})

test_that("validate_vec_complete fails", {
    result <- validate_vec_complete(c(0, 0, 0, NA))

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_weight} contains missing values."
    )
})
