test_that("check_numeric", {
    expect_no_error(
        check_numeric(c(0.1, 0.2, 0.3, NA, NA))
    )

    expect_no_error(
        check_numeric(
            NULL,
            allow_null = TRUE
        )
    )

    expect_error(
        check_numeric(
            NULL,
            allow_null = FALSE
        )
    )

    expect_no_error(
        check_numeric(1:4)
    )

    expect_error(
        check_numeric("foo"),
        '`"foo"` must be a numeric, not the string "foo".'
    )

    # allow a vector of NAs
    expect_no_error(
        check_numeric(
            c(NA, NA),
            allow_na = TRUE
        )
    )

    expect_no_error(
        check_numeric(
            c(0.5, NA, NA),
            allow_na = TRUE
        )
    )

    expect_error(
        check_numeric(c(NA, NA)),
        "`c(NA, NA)` must be a numeric, not a logical vector.",
        fixed = TRUE
    )

    # check_numeric does not error for integers
    expect_no_error(check_numeric(c(0L, 0L, 1L)))

    # or for integerish
    expect_no_error(check_numeric(c(0, 0, 1)))
})

test_that("check_numeric_matrix", {
    expect_no_error(
        check_numeric_matrix(
            matrix(
                c(
                    0.1, 0.2, 0.3, 0.4
                )
            )
        )
    )

    expect_no_error(
        check_numeric_matrix(
            NULL,
            allow_null = TRUE
        )
    )

    expect_error(
        check_numeric_matrix(
            NULL,
            allow_null = FALSE
        )
    )

    # works with integers
    expect_no_error(
        check_numeric_matrix(
            matrix(1:4)
        )
    )

    expect_error(
        check_numeric_matrix(1:4),
        "`1:4` must be a numeric matrix, not an integer vector."
    )

    expect_error(
        check_numeric_matrix("foo"),
        '`"foo"` must be a numeric matrix, not the string "foo".'
    )

    expect_error(
        check_numeric_matrix(
            matrix(
                letters[1:9],
                nrow = 3
            )
        ),
        "`matrix(letters[1:9], nrow = 3)` must be a numeric matrix",
        fixed = TRUE
    )
})

test_that("check_integerish", {
    # integer-ish is less strict
    expect_no_error(check_integerish(100))
    expect_no_error(check_integerish(100L))
    expect_error(
        check_integerish("foo"),
        '`"foo"` must be integer-like, not the string "foo".'
    )
    expect_error(
        check_integerish(TRUE),
        "`TRUE` must be integer-like, not `TRUE`."
    )

    # the max integer value supported in R is 2^31 - 1
    # integer-like, but cannot actually be cast or coerced to integer
    expect_no_error(check_integerish(2^31))

    expect_no_error(check_integerish(NULL, allow_null = TRUE))
})

test_that("check_pvals validates p-value range and finiteness", {
    expect_no_error(check_pvals(matrix(c(0, 0.5, 1, 0.01), nrow = 2)))
    expect_no_error(check_pvals(matrix(numeric(0), nrow = 0, ncol = 3)))

    for (bad in list(NA_real_, NaN, -0.1, 1.5, Inf, -Inf)) {
        p <- matrix(c(0.1, bad, 0.2, 0.3), nrow = 2)
        expect_error(
            check_pvals(p),
            "must contain values between 0 and 1"
        )
    }
})
