# individual validators --------------------------------------------------

# global validator -------------------------------------------------------
test_that("validate_multigrain_graph passes", {
    expect_no_error({
        validated_mg <- validate_multigrain_graph(
            new_multigrain_graph(
                hyp_weight = c(0.1, 0.2, 0.7),
                trans_matrix = matrix(
                    c(
                        0, 0, 1,
                        0.5, 0, 0.5,
                        0.9, 0.1, 0
                    ),
                    nrow = 3,
                    byrow = TRUE
                )
            )
        )
    })

    expect_s3_class(validated_mg, "multigrain_graph")

    # verbose
    expect_snapshot(
        validate_multigrain_graph(
            new_multigrain_graph(
                hyp_weight = c(0.1, 0.2, 0.7),
                trans_matrix = matrix(
                    c(
                        0, 0, 1,
                        0.5, 0, 0.5,
                        0.9, 0.1, 0
                    ),
                    nrow = 3,
                    byrow = TRUE
                )
            ),
            verbose = "detail"
        )
    )
})

test_that("validate_multigrain_graph fails", {
    expect_snapshot(error = TRUE, {
        validate_multigrain_graph(
            new_multigrain_graph(
                hyp_weight = c(0.1, 0.2, 0.7, 0.1),
                trans_matrix = matrix(
                    c(
                        0, 0, 1.1,
                        0.5, 0, 0.5,
                        0.9, -0.1, 0
                    ),
                    nrow = 3,
                    byrow = TRUE
                )
            )
        )
    })

    # verbose info
    expect_snapshot(error = TRUE, {
        validate_multigrain_graph(
            new_multigrain_graph(
                hyp_weight = c(0.1, 0.2, 0.7, 0.1),
                trans_matrix = matrix(
                    c(
                        0, 0, 1.1,
                        0.5, 0, 0.5,
                        0.9, -0.1, 0
                    ),
                    nrow = 3,
                    byrow = TRUE
                )
            ),
            verbose = "info"
        )
    })

    # verbose detail
    expect_snapshot(error = TRUE, {
        validate_multigrain_graph(
            new_multigrain_graph(
                hyp_weight = c(0.1, 0.2, 0.7, 0.1),
                trans_matrix = matrix(
                    c(
                        0, 0, 1.1,
                        0.5, 0, 0.5,
                        0.9, -0.1, 0
                    ),
                    nrow = 3,
                    byrow = TRUE
                )
            ),
            verbose = "detail"
        )
    })
})


test_that("validate_multigrain_graph with sum_to_one_constraint", {
    # sum_to_one_constraint not enforced
    expect_snapshot(
        validate_multigrain_graph(
            new_multigrain_graph(
                hyp_weight = c(0.1, 0.2, 0.7),
                trans_matrix = matrix(
                    c(
                        0, 0, 1,
                        0.5, 0, 0.5,
                        # this row does not add up to 1
                        0.9, 0, 0
                    ),
                    nrow = 3,
                    byrow = TRUE
                )
            ),
            sum_to_one_constraint = FALSE,
            verbose = "detail"
        )
    )

    # sum_to_one_constraint not enforced
    expect_snapshot(
        error = TRUE,
        validate_multigrain_graph(
            new_multigrain_graph(
                hyp_weight = c(0.1, 0.2, 0.7),
                trans_matrix = matrix(
                    c(
                        0, 0, 1,
                        0.5, 0, 0.5,
                        # this row does not add up to 1
                        0.9, 0, 0
                    ),
                    nrow = 3,
                    byrow = TRUE
                )
            ),
            sum_to_one_constraint = TRUE,
            verbose = "detail"
        )
    )
})

test_that("validate_multigrain_graph with error_on_fail", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7),
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                # this row does not add up to 1
                0.9, 0, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    # error_on_fail defaults to TRUE, but it offers a bypass mechanism
    expect_snapshot(
        error = TRUE,
        validate_multigrain_graph(
            mg,
            verbose = "detail"
        )
    )

    # with error_on_fail FALSE
    expect_snapshot(
        validate_multigrain_graph(
            mg,
            verbose = "detail",
            error_on_fail = FALSE
        )
    )
})

# is_valid_multigrain_graph ----------------------------------------------
test_that("is_valid_multigrain_graph", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7),
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    expect_true(is_valid_multigrain_graph(mg))

    attr(mg, "valid") <- FALSE
    expect_false(is_valid_multigrain_graph(mg))

    attr(mg, "valid") <- logical()
    expect_false(is_valid_multigrain_graph(mg))
})
