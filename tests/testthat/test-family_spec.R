test_that("new_family_spec() can create an empty object", {
    empty_fs <- new_family_spec()

    expect_s3_class(empty_fs, "multigrain_family_spec")
    expect_named(empty_fs, c("members", "test", "sequence"))
    expect_identical(empty_fs$sequence, list())
    expect_identical(family_spec_get_m(empty_fs), 0L)
})

test_that("family_spec() works", {
    fams <- family_spec(
        list(primary = 1, secondary = c(4, 2, 3)),
        test = "hommel"
    )

    expect_s3_class(fams, "multigrain_family_spec")
    expect_identical(
        fams$members,
        list(primary = 1L, secondary = 2:4)
    )
    expect_identical(fams$test, c(primary = "hommel", secondary = "hommel"))
    expect_identical(family_spec_get_m(fams), 4L)
})

test_that("family_spec() preserves the as-supplied order in `sequence`", {
    fams <- family_spec(
        list(primary = 1, secondary = c(4, 2, 3)),
        test = "hommel"
    )

    # members is sorted; sequence keeps the order as supplied
    expect_identical(fams$members, list(primary = 1L, secondary = 2:4))
    expect_identical(
        fams$sequence,
        list(primary = 1L, secondary = c(4L, 2L, 3L))
    )

    # This holds for every method, not just "fixed-sequence"
    fams_holm <- family_spec(list(c(3, 1, 2)), test = "holm")
    expect_identical(fams_holm$members, list(F1 = 1:3))
    expect_identical(fams_holm$sequence, list(F1 = c(3L, 1L, 2L)))
})

test_that("family_spec() names unnamed families", {
    fams <- family_spec(list(1, 2:3), test = "hommel")

    expect_named(fams$members, c("F1", "F2"))
    expect_named(fams$test, c("F1", "F2"))
})

test_that("family_spec() takes one test per family", {
    fams <- family_spec(list(1, 2:3, 4), test = c("holm", "hochberg", "hommel"))

    expect_identical(unname(fams$test), c("holm", "hochberg", "hommel"))
})

test_that("family_spec() accepts \"fixed-sequence\"", {
    fams <- family_spec(list(1, c(3, 1, 2) + 1), test = "fixed-sequence")
    expect_identical(unname(fams$test), c("fixed-sequence", "fixed-sequence"))

    fams_mixed <- family_spec(
        list(1, 2:4, 5),
        test = c("hommel", "fixed-sequence", "holm")
    )
    expect_identical(
        unname(fams_mixed$test),
        c("hommel", "fixed-sequence", "holm")
    )
})

test_that("family_spec() validates `members`", {
    expect_snapshot(error = TRUE, {
        family_spec(1:3, test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(), test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(1, 2.5), test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(1, integer(0), 2), test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(0:1, 2), test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(1:2, 2:3), test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(1, 3), test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(1, 4), test = "hommel")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(a = 1, 2), test = "hommel")
    })
    # nolint start: duplicate_argument_linter.
    expect_snapshot(error = TRUE, {
        family_spec(list(a = 1, a = 2), test = "hommel")
    })
    # nolint end
    expect_error(
        family_spec(list(1, Inf), test = "hommel"),
        "must be positive whole numbers"
    )
})

test_that("family_spec() validates `test`", {
    expect_error(
        family_spec(list(1, 2)),
        "`test` must be a character vector, not absent."
    )
    expect_snapshot(error = TRUE, {
        family_spec(list(1, 2), test = "bonferroni")
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(1, 2, 3), test = c("holm", "hommel"))
    })
    expect_snapshot(error = TRUE, {
        family_spec(list(1, 2), test = 1)
    })
})

test_that("family_spec() matches named `test` by family name", {
    fams <- family_spec(
        list(prim = 1, sec = 2:3, other = 4),
        test = c(sec = "holm", other = "hochberg", prim = "hommel")
    )
    expect_identical(
        fams$test,
        c(prim = "hommel", sec = "holm", other = "hochberg")
    )

    # Named scalar works for a single named family
    fams1 <- family_spec(list(prim = 1:2), test = c(prim = "holm"))
    expect_identical(fams1$test, c(prim = "holm"))

    # Named test with unnamed members
    expect_error(
        family_spec(list(1, 2), test = c(a = "holm", b = "hommel")),
        "can only be named when"
    )
    # Partial names
    expect_error(
        family_spec(list(prim = 1, sec = 2), test = c(prim = "holm", "hommel")),
        "fully named or not named at all"
    )
    # Duplicate names
    # nolint start: duplicate_argument_linter.
    expect_error(
        family_spec(
            list(prim = 1, sec = 2),
            test = c(prim = "holm", prim = "hommel")
        ),
        "must be unique"
    )
    # nolint end
    # Unknown name (with matching length)
    expect_error(
        family_spec(
            list(prim = 1, sec = 2),
            test = c(prim = "holm", wrong = "hommel")
        ),
        "wrong"
    )
    # Missing name (named vector too short)
    expect_error(
        family_spec(
            list(prim = 1, sec = 2, other = 3),
            test = c(prim = "holm", sec = "hommel")
        ),
        "other"
    )
    # Named scalar with >1 families
    expect_error(
        family_spec(list(prim = 1, sec = 2), test = c(prim = "holm")),
        "sec"
    )
})

test_that("family_spec_get_index() gives the family of each hypothesis", {
    fams <- family_spec(list(c(1, 4), 2, c(3, 5)), test = "hommel")

    expect_identical(family_spec_get_index(fams), c(1L, 2L, 3L, 1L, 3L))
})

test_that(
    "family_spec_get_test() gives the 0-based method code of each family",
    {
        fams <- family_spec(
            list(1, 2:3, 4:5, 6),
            test = c("hommel", "hochberg", "holm", "fixed-sequence")
        )

        expect_identical(family_spec_get_test(fams), c(0L, 1L, 2L, 3L))
    }
)

test_that(
    "family_spec_get_sequence() gives the as-supplied order of each family",
    {
        fams <- family_spec(list(c(4, 1), 2, c(5, 3)), test = "hommel")

        expect_identical(
            family_spec_get_sequence(fams),
            list(c(3L, 0L), 1L, c(4L, 2L))
        )
    }
)

test_that("check_family_spec()", {
    fams <- family_spec(list(1, 2:3), test = "hommel")

    expect_no_error(check_family_spec(fams))
    expect_no_error(check_family_spec(NULL, allow_null = TRUE))
    expect_snapshot(error = TRUE, {
        check_family_spec(list(1, 2:3))
    })

    stale <- fams
    stale$sequence <- NULL
    expect_error(
        check_family_spec(stale),
        "malformed or outdated"
    )

    bad_m <- fams
    attr(bad_m, "m") <- 3
    expect_error(
        check_family_spec(bad_m),
        "Recreate it with"
    )

    bad_seq_len <- fams
    bad_seq_len$sequence <- list(1L)
    expect_error(
        check_family_spec(bad_seq_len),
        "malformed or outdated"
    )
})

test_that("check_families_dims()", {
    fams <- family_spec(list(1, 2:3), test = "hommel")
    pvals <- matrix(0.5, nrow = 2, ncol = 3)

    expect_no_error(check_families_dims(fams, pvals, num_nodes = 2))
    expect_snapshot(error = TRUE, {
        check_families_dims(fams, pvals[, 1:2], num_nodes = 2)
    })
    expect_snapshot(error = TRUE, {
        check_families_dims(fams, pvals, num_nodes = 3)
    })
})

test_that(".prepare_pvals() adjusts within families only when supplied", {
    pvals <- pvals_fixture[1:100, 1:4]
    fams <- family_spec(list(1, 2:4), test = c("hommel", "holm"))

    expect_identical(.prepare_pvals(pvals, NULL), pvals)

    expected <- pvals
    expected[, 2:4] <- t(apply(
        pvals[, 2:4],
        1,
        stats::p.adjust,
        method = "holm"
    ))
    expect_identical(.prepare_pvals(pvals, fams), unname(expected))
})

test_that(".prepare_pvals() leaves fixed-sequence families unadjusted", {
    pvals <- pvals_fixture[1:100, 1:4]
    fams <- family_spec(list(1, 2:4), test = c("hommel", "fixed-sequence"))

    expected <- pvals
    expected[, 1] <- pvals[, 1]  # k = 1: hommel is also the identity

    expect_identical(.prepare_pvals(pvals, fams), unname(expected))
})

test_that("family_spec print and summary methods", {
    fams <- family_spec(
        list(primary = 1, secondary = 2:4),
        test = c("hommel", "hochberg")
    )

    expect_snapshot(print(fams))
    expect_snapshot(summary(fams))
})

test_that("family_spec print and summary show declared order for fixed-seq", {
    fams <- family_spec(
        list(primary = 1, secondary = c(4, 2, 3), other = 5),
        test = c("hommel", "fixed-sequence", "fixed-sequence")
    )

    expect_snapshot(print(fams))
    expect_snapshot(summary(fams))
})
