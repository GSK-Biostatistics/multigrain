test_that("validate_graph_constraint passes", {
    expect_no_error({
        validated_gc <- validate_graph_constraint(
            graph_constraint(
                c(NA, NA, 0, 0, 0),
                matrix(
                    c(
                        0, 0.8, 0.2, 0, 0,
                        NA, 0, 0, NA, 0,
                        0, 0.9, 0, 0.1, 0,
                        0.9, NA, NA, 0, 0,
                        1, 0, 0, 0, 0
                    ),
                    nrow = 5,
                    byrow = TRUE
                )
            )
        )
    })

    expect_s3_class(validated_gc, "multigrain_graph_constraint")

    # chatty
    expect_snapshot({
        validated_gc <- validate_graph_constraint(
            graph_constraint(
                c(NA, NA, 0, 0, 0),
                matrix(
                    c(
                        0, 0.8, 0.2, 0, 0,
                        NA, 0, 0, NA, 0,
                        0, 0.9, 0, 0.1, 0,
                        0.9, NA, NA, 0, 0,
                        1, 0, 0, 0, 0
                    ),
                    nrow = 5,
                    byrow = TRUE
                )
            ),
            verbose = "detail"
        )
    })
})

test_that("validate_graph_constraint fails", {
    # all checks fail
    expect_snapshot(error = TRUE, {
        validate_graph_constraint(
            new_graph_constraint(
                c(NA, NA, 0, 0),
                matrix(
                    # 6x5 matrix and m = 3 => also not square
                    c(
                        0, 0.8,  0.3,   0,   0, # complete row sum > 1
                        NA,  0, -0.1,  NA,   0, # negative value
                        0, 0.8,    0, 0.1,  NA, # single NA
                        1.1, 0,   NA,   0,  NA, # value greater than 1
                        NA,  0,   NA,   0, 0.1, # diag
                        0,   0,    0, 0.1,   0, # complete row sum < 1
                        0,  NA,   NA,   1,   0  # incomplete row sum == 1
                    ),
                    nrow = 7,
                    byrow = TRUE
                )
            )
        )
    })
})


# validate_gc_not_full ---------------------------------------------------

test_that("validate_gc_not_full works", {
    # no optimisable values
    expect_validation_fail(
        validate_gc_not_full(
            new_graph_constraint(
                c(1, 0, 0),
                matrix(
                    c(
                        0, 1, 0,
                        0.3, 0, 0.7,
                        1, 0, 0
                    )
                )
            )
        )
    )

    expect_validation_pass(
        validate_gc_not_full(
            new_graph_constraint(
                c(1, 0, 0),
                matrix(
                    c(
                        0,  1,  0,
                        NA, 0, NA,
                        1,  0,  0
                    )
                )
            )
        )
    )
})


test_that("graph_constraint() fails when no optimisable values", {
    expect_snapshot(error = TRUE, {
        graph_constraint(
            c(1, 0, 0),
            rbind(
                c(0, 1, 0),
                c(0.3, 0, 0.7),
                c(1, 0, 0)
            )
        )
    })
})

# TODO review if the below test is still needed

test_that("trans_constraint row sum validation with small differences", {
    # build a trans_constraint with small floating point differences
    test_trans_constraint <- matrix_tolerance(5, tolerance = 10e-13)

    # row sums are not identical to 1
    expect_false(
        identical(
            rowSums(test_trans_constraint),
            1
        )
    )

    # but they are equal to 1 (with the allowed tolerance)
    expect_equal(
        rowSums(test_trans_constraint),
        rep(1, 5),
        tolerance = 10e-12
    )

    # graph_constraint() should work (be tolerant of this small difference)
    # complete rows and sum is 1 (with tolerance)
    expect_no_error(
        graph_constraint(
            trans_constraint = test_trans_constraint
        )
    )

    # test with one row equal to 1 (even with tolerance 0)
    test_trans_constraint[1, ] <- c(0, 0, 0, 0, 1)

    # graph_constraint() fails with tolerance = 0
    expect_snapshot(error = TRUE, {
        graph_constraint(
            trans_constraint = test_trans_constraint,
            tolerance = 0
        )
    })
})
