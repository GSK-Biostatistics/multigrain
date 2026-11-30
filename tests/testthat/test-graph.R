# new_multigrain_graph ---------------------------------------------------

test_that("new_multigrain_graph() can create an empty object", {
    empty_graph <- new_multigrain_graph()

    expect_s3_class(empty_graph, "multigrain_graph")

    expect_named(
        empty_graph,
        c("hyp_weight", "trans_matrix")
    )

    expect_true(
        rlang::is_empty(empty_graph$hyp_weight)
    )
    expect_true(
        rlang::is_empty(empty_graph$trans_matrix)
    )
})

test_that("new_multigrain_graph() works", {
    expect_s3_class(
        new_multigrain_graph(
            hyp_weight = rep(0, times = 4),
            trans_matrix = matrix(
                rep(0, times = 16),
                nrow = 4
            )
        ),
        "multigrain_graph"
    )
})

test_that("new_multigrain_graph() complains with undesired inputs", {
    # hyp_weight is not a double
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = "a"
        )
    })

    # trans_matrix is not a double
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = c(0, 0, 0),
            trans_matrix = "b"
        )
    })

    # trans_matrix is not a matrix
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = c(0, 0, 0),
            trans_matrix = c(0, 0, 0)
        )
    })

    # sum_to_one_constraint is not a logical
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = c(0.5, 0.5, 0),
            trans_matrix = matrix(
                c(
                    0, 0.2, 0.8,
                    0.3, 0, 0.7,
                    0.1, 0.9, 0
                ),
                nrow = 3,
                byrow = TRUE
            ),
            sum_to_one_constraint = "foo"
        )
    })

    # tolerance is not a double
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = c(0.5, 0.5, 0, 0),
            trans_matrix = matrix(
                c(
                    0, 0.1, 0.9, 0,
                    0.2, 0, 0.8, 0,
                    0.3, 0.7, 0, 0,
                    0.4, 0.6, 0, 0
                ),
                nrow = 4,
                byrow = TRUE
            ),
            tolerance = "a"
        )
    })
})

# multigrain_graph -------------------------------------------------------
test_that("multigrain_graph() works", {
    mg <- multigrain_graph(
        hyp_weight = rep(0, times = 4),
        trans_matrix = matrix(
            c(
                0, 0.1, 0.2, 0.7,
                0.2, 0, 0.3, 0.5,
                0.3, 0.4, 0, 0.3,
                0.4, 0.5, 0.1, 0
            ),
            nrow = 4,
            byrow = TRUE
        )
    )

    expect_s3_class(mg, "multigrain_graph")

    expect_named(
        mg,
        c("hyp_weight", "trans_matrix")
    )
})


# is_multigrain_graph ----------------------------------------------------
test_that("is_multigrain_graph", {
    mg <- multigrain_graph(
        hyp_weight = rep(0, times = 4),
        trans_matrix = matrix(
            c(
                0, 0.1, 0.2, 0.7,
                0.2, 0, 0.3, 0.5,
                0.3, 0.4, 0, 0.3,
                0.4, 0.5, 0.1, 0
            ),
            nrow = 4,
            byrow = TRUE
        )
    )

    expect_true(is_multigrain_graph(mg))
    expect_false(is_multigrain_graph("foo"))
})


# check_multigrain_graph -------------------------------------------------
test_that("check_multigrain_graph", {
    mg <- multigrain_graph(
        hyp_weight = rep(0, times = 4),
        trans_matrix = matrix(
            c(
                0, 0.1, 0.2, 0.7,
                0.2, 0, 0.3, 0.5,
                0.3, 0.4, 0, 0.3,
                0.4, 0.5, 0.1, 0
            ),
            nrow = 4,
            byrow = TRUE
        )
    )

    expect_no_error(check_multigrain_graph(mg))
    expect_no_error(check_multigrain_graph(NULL, allow_null = TRUE))

    expect_snapshot(
        error = TRUE,
        check_multigrain_graph("foo")
    )
})
