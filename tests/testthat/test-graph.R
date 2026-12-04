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
    # hyp_weight is not numeric
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = "a"
        )
    })

    # trans_matrix is not numeric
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

    # tolerance is not double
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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


# Accessors --------------------------------------------------------------

test_that("graph_get_m", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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

    expect_no_error(graph_get_m(mg))
    expect_identical(graph_get_m(mg), 4L)

    expect_snapshot(
        error = TRUE,
        graph_get_m("foo")
    )
})

test_that("graph_get_validation_status", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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

    expect_no_error({
        validation_status <- graph_get_validation_status(mg)
    })

    expect_s3_class(validation_status, "tbl_df")
    expect_named(validation_status, c("check", "passed", "message"))

    expect_snapshot(
        error = TRUE,
        graph_get_validation_status("foo")
    )
})

test_that("graph_get_tolerance", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
        trans_matrix = matrix(
            c(
                0, 0.1, 0.2, 0.7,
                0.2, 0, 0.3, 0.5,
                0.3, 0.4, 0, 0.3,
                0.4, 0.5, 0.1, 0
            ),
            nrow = 4,
            byrow = TRUE
        ),
        tolerance = 0.01
    )

    expect_no_error({
        tolerance <- graph_get_tolerance(mg)
    })

    expect_identical(tolerance, 0.01)
})

test_that("multigrain_graph accepts an integer tolerance", {
    expect_no_error(
        mg <- multigrain_graph(
            hyp_weight = c(0.5, 0.5),
            trans_matrix = matrix(
                c(0, 1, 1, 0),
                nrow = 2
            ),
            tolerance = 0L
        )
    )

    expect_identical(graph_get_tolerance(mg), 0)
})


# Print method -----------------------------------------------------------
test_that("multigrain_graph print method works", {
    expect_snapshot(
        multigrain_graph(
            hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
    )

    expect_null(print.multigrain_graph(NULL))
})

test_that("new_multigrain_graph() complains with undesired inputs", {
    # hyp_weight is not numeric
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = "a"
        )
    })

    # trans_matrix is not double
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

    # tolerance is not double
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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


# Accessors --------------------------------------------------------------

test_that("graph_get_m", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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

    expect_no_error(graph_get_m(mg))
    expect_identical(graph_get_m(mg), 4L)

    expect_snapshot(
        error = TRUE,
        graph_get_m("foo")
    )
})

test_that("graph_get_validation_status", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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

    expect_no_error({
        validation_status <- graph_get_validation_status(mg)
    })

    expect_s3_class(validation_status, "tbl_df")
    expect_named(validation_status, c("check", "passed", "message"))

    expect_snapshot(
        error = TRUE,
        graph_get_validation_status("foo")
    )
})

test_that("graph_get_tolerance", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
        trans_matrix = matrix(
            c(
                0, 0.1, 0.2, 0.7,
                0.2, 0, 0.3, 0.5,
                0.3, 0.4, 0, 0.3,
                0.4, 0.5, 0.1, 0
            ),
            nrow = 4,
            byrow = TRUE
        ),
        tolerance = 0.01
    )

    expect_no_error({
        tolerance <- graph_get_tolerance(mg)
    })

    expect_identical(tolerance, 0.01)
})

test_that("multigrain_graph accepts an integer tolerance", {
    expect_no_error(
        mg <- multigrain_graph(
            hyp_weight = c(0.5, 0.5),
            trans_matrix = matrix(
                c(0, 1, 1, 0),
                nrow = 2
            ),
            tolerance = 0L
        )
    )

    expect_identical(graph_get_tolerance(mg), 0)
})


# Print method -----------------------------------------------------------
test_that("multigrain_graph print method works", {
    expect_snapshot(
        multigrain_graph(
            hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
    )

    expect_null(print.multigrain_graph(NULL))
})

test_that("new_multigrain_graph() complains with undesired inputs", {
    # hyp_weight is not double
    expect_snapshot(error = TRUE, {
        new_multigrain_graph(
            hyp_weight = "a"
        )
    })

    # trans_matrix is not double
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

    # tolerance is not double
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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


# Accessors --------------------------------------------------------------

test_that("graph_get_m", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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

    expect_no_error(graph_get_m(mg))
    expect_identical(graph_get_m(mg), 4L)

    expect_snapshot(
        error = TRUE,
        graph_get_m("foo")
    )
})

test_that("graph_get_validation_status", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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

    expect_no_error({
        validation_status <- graph_get_validation_status(mg)
    })

    expect_s3_class(validation_status, "tbl_df")
    expect_named(validation_status, c("check", "passed", "message"))

    expect_snapshot(
        error = TRUE,
        graph_get_validation_status("foo")
    )
})

test_that("graph_get_tolerance", {
    mg <- multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
        trans_matrix = matrix(
            c(
                0, 0.1, 0.2, 0.7,
                0.2, 0, 0.3, 0.5,
                0.3, 0.4, 0, 0.3,
                0.4, 0.5, 0.1, 0
            ),
            nrow = 4,
            byrow = TRUE
        ),
        tolerance = 0.01
    )

    expect_no_error({
        tolerance <- graph_get_tolerance(mg)
    })

    expect_identical(tolerance, 0.01)
})

test_that("multigrain_graph accepts an integer tolerance", {
    expect_no_error(
        mg <- multigrain_graph(
            hyp_weight = c(0.5, 0.5),
            trans_matrix = matrix(
                c(0, 1, 1, 0),
                nrow = 2
            ),
            tolerance = 0L
        )
    )

    expect_identical(graph_get_tolerance(mg), 0)
})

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

# Print method -----------------------------------------------------------
test_that("multigrain_graph print method works", {
    expect_snapshot(
        multigrain_graph(
            hyp_weight = c(0.1, 0.2, 0.3, 0.4),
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
    )

    expect_null(print.multigrain_graph(NULL))
})


# Validation -------------------------------------------------------------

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
