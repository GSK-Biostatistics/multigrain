test_that("check_equal() and check_not_equal() work", {
    expect_false(
        check_equal(c(1 - 10e-13, NA), 1)
    )

    expect_true(
        check_equal(1 - 10e-13, 1)
    )

    expect_false(
        check_equal(1 - 10e-13, 1, tolerance = 10e-14)
    )

    test_trans_constraint <- matrix_tolerance(5, tolerance = 10e-13)

    expect_true(
        check_equal(rowSums(test_trans_constraint), 1)
    )

    expect_false(
        check_equal(rowSums(test_trans_constraint), 1, tolerance = 0)
    )

    expect_true(
        check_not_equal(rowSums(test_trans_constraint), 1, tolerance = 0)
    )

    expect_true(
        check_equal(rowSums(test_trans_constraint), 1)
    )
})

test_that("check_equal() applies tolerance elementwise, not as a mean difference", {
    # all.equal() computes a single mean relative/absolute difference across
    # all non-identical entries, so a single out-of-tolerance entry (3e-8) can
    # be masked by averaging against entries that are well within tolerance
    # (1e-10). check_equal() should instead flag this vector as not all equal
    # to 1, since vec_check_equal() (an element-wise comparison) says so.
    row_sums <- c(1 + 3e-8, 1 - 1e-10, 1 - 1e-10)

    expect_identical(
        vec_check_equal(row_sums, 1),
        c(FALSE, TRUE, TRUE)
    )

    expect_false(check_equal(row_sums, 1))
})

test_that("vec_check_equal() and vec_check_not_equal()", {
    expect_identical(
        vec_check_equal(c(1 - 10e-13, NA), 1),
        c(TRUE, FALSE)
    )

    expect_identical(
        vec_check_not_equal(c(1 - 10e-13, NA), 1),
        c(FALSE, TRUE)
    )
})
