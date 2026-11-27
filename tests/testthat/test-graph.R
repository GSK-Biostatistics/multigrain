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
