test_that("new_validation_status", {
    status <- new_validation_status()

    expect_s3_class(status, "validation_status")
    expect_s3_class(status, "tbl_df")
    expect_named(status, c("check", "passed", "message", "is_detail"))
})

test_that("validation_status constructs a tibble subclass", {
    status <- validation_status(
        check = c("a", "b"),
        passed = c(TRUE, FALSE),
        message = c("ok", "not ok"),
        is_detail = c(FALSE, FALSE)
    )

    expect_s3_class(status, "validation_status")
    expect_s3_class(status, "tbl_df")
    expect_named(status, c("check", "passed", "message", "is_detail"))
})

test_that("validation_status complains with mismatched lengths", {
    expect_snapshot(
        error = TRUE,
        validation_status(
            check = c("a", "b"),
            passed = c(TRUE, FALSE),
            message = c("ok", "not ok"),
            is_detail = c(FALSE, FALSE, FALSE)
        )
    )
})

test_that("all_passed", {
    expect_true(
        all_passed(
            validation_status(
                check = c("a", "b"),
                passed = c(TRUE, TRUE),
                message = c("ok", "ok"),
                is_detail = c(FALSE, FALSE)
            )
        )
    )

    expect_false(
        all_passed(
            validation_status(
                check = c("a", "b"),
                passed = c(TRUE, FALSE),
                message = c("ok", "bad"),
                is_detail = c(FALSE, FALSE)
            )
        )
    )
})

test_that("failed_messages", {
    status <- validation_status(
        check = c("a", "b", "c"),
        passed = c(TRUE, FALSE, FALSE),
        message = c("ok", "not ok", "also not ok"),
        is_detail = c(FALSE, FALSE, FALSE)
    )

    expect_identical(
        failed_messages(status),
        c(x = "not ok", x = "also not ok") # nolint: duplicate_argument_linter
    )
})

test_that("failed_messages returns a named vector ready for cli_abort", {
    status <- validation_status(
        check = c("a", "b", "c"),
        passed = c(FALSE, FALSE, TRUE),
        message = c(
            "Overall check failed",
            "Row 1: failed something",
            "Row 2: ok"
        ),
        is_detail = c(FALSE, TRUE, TRUE)
    )

    expect_identical(
        failed_messages(status),
        c(
            x = "Overall check failed",
            `*` = "Row 1: failed something"
        )
    )
})

test_that("print.validation_status works", {
    status <- validation_status(
        check = c("a", "b", "c"),
        passed = c(TRUE, FALSE, FALSE),
        message = c("ok", "not ok", "another one bites the dust"),
        is_detail = c(FALSE, FALSE, FALSE)
    )

    expect_snapshot(print(status))
})

test_that("print.validation_status indents Row detail lines", {
    status <- validation_status(
        check = c("a", "b", "c"),
        passed = c(TRUE, FALSE, TRUE),
        message = c(
            "Overall check passed",
            "Row 1: failed something",
            "Row 2: ok"
        ),
        is_detail = c(FALSE, TRUE, TRUE)
    )

    expect_snapshot(print(status))
})

test_that("as_validation_status works with a list or a tibble / data.frame", {
    x <- list(
        check = c("a", "b"),
        passed = c(TRUE, FALSE),
        message = c("ok", "not ok"),
        is_detail = c(FALSE, TRUE)
    )

    list_as_status <- as_validation_status(x)

    expect_s3_class(list_as_status, "validation_status")

    expect_identical(
        list_as_status,
        validation_status(
            check = c("a", "b"),
            passed = c(TRUE, FALSE),
            message = c("ok", "not ok"),
            is_detail = c(FALSE, TRUE)
        )
    )

    tibble_as_status <- x |>
        tibble::as_tibble() |>
        as_validation_status()

    expect_s3_class(tibble_as_status, "validation_status")

    expect_identical(
        list_as_status,
        tibble_as_status
    )
})

test_that("as_validation_status defaults is_detail to FALSE when missing", {
    x <- list(
        check = c("a", "b"),
        passed = c(TRUE, FALSE),
        message = c("ok", "not ok")
    )

    status <- as_validation_status(x)

    expect_identical(
        status,
        validation_status(
            check = c("a", "b"),
            passed = c(TRUE, FALSE),
            message = c("ok", "not ok"),
            is_detail = c(FALSE, FALSE)
        )
    )
})
