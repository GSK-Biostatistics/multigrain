test_that("safe_cast_to_double cast to double and preserves attributes", {
    # preserves matrix dimensions
    a <- matrix(1:9, nrow = 3, byrow = TRUE)

    expect_type(a, "integer")
    expect_identical(
        attributes(a),
        list(dim = c(3L, 3L))
    )

    expect_type(safe_cast_to_double(a), "double")
    expect_identical(
        attributes(a),
        attributes(safe_cast_to_double(a))
    )

    # preserves vector names
    b <- c(foo = 1L, bar = 0L)

    expect_type(b, "integer")
    expect_identical(
        attributes(b),
        list(names = c("foo", "bar"))
    )

    expect_type(safe_cast_to_double(b), "double")
    expect_identical(
        attributes(b),
        attributes(safe_cast_to_double(b))
    )

    # for a named matrix preserves both dims and dimnames
    g <- a
    dimnames(g) <- list(c("H1", "H2", "H3"), c("H1", "H2", "H3"))

    expect_type(g, "integer")
    expect_identical(
        attributes(g),
        list(
            dim = c(3L, 3L),
            dimnames = list(
                c("H1", "H2", "H3"),
                c("H1", "H2", "H3")
            )
        )
    )

    expect_type(safe_cast_to_double(g), "double")
    expect_identical(
        attributes(g),
        attributes(safe_cast_to_double(g))
    )
})

test_that("safe_cast_to_double preserves random attributes", {
    a <- 1:9
    attr(a, "foo") <- "bar"

    expect_type(a, "integer")
    expect_identical(
        attributes(a),
        list(foo = "bar")
    )

    expect_type(safe_cast_to_double(a), "double")
    expect_identical(
        attributes(a),
        attributes(safe_cast_to_double(a))
    )
})

test_that("safe_cast_to_double works with NAs", {
    a <- c(foo = NA, bar = NA, baz = NA)

    expect_type(a, "logical")
    expect_identical(
        attributes(a),
        list(names = c("foo", "bar", "baz"))
    )

    expect_type(safe_cast_to_double(a), "double")
    expect_identical(
        attributes(a),
        attributes(safe_cast_to_double(a))
    )
})

test_that("safe_cast_to_double works with NULLs", {
    expect_null(safe_cast_to_double(NULL))
})
