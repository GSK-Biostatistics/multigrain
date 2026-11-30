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

test_that("get_validation_status works", {
    a <- 1
    attr(a, "validation_status") <- "foo"

    expect_identical(get_validation_status(a), "foo")
})
