test_that("print_validation_status works", {
    status <- tibble::tibble(
        check = c("a", "b", "c"),
        passed = c(TRUE, FALSE, FALSE),
        message = c("ok", "not ok", "another one bites the dust")
    )

    expect_snapshot(
        print_validation_status(status)
    )
})

test_that("check_result_tibble", {
    expect_identical(
        check_result_tibble(
            check = c("a", "b", "c"),
            passed = c(TRUE, FALSE, FALSE),
            message = c("ok", "not ok", "another one bites the dust")
        ),
        tibble::tibble(
            check = c("a", "b", "c"),
            passed = c(TRUE, FALSE, FALSE),
            message = c("ok", "not ok", "another one bites the dust")
        )
    )

    result <- check_result_tibble(
        check = "foo",
        passed = TRUE,
        message = "not ok"
    )

    expect_s3_class(result, "tbl_df")
})
