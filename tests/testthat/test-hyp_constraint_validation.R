# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)


test_that("validate_graph_constraint() picks up hypothesis weight issues", {
    tc <- matrix(
        c(
            0, 0, NA, NA, 0.5,
            0, 0, 1, 0, 0,
            0, 0, 0, 1, 0,
            0, 0, 0, 0, 1,
            1, 0, 0, 0, 0
        ),
        nrow = 5,
        byrow = TRUE
    )

    # no error when hc is incomplete, the sum of the weights is less than 1 and
    # there are enough weights to optimise
    expect_no_error(
        validate_graph_constraint(
            graph_constraint(
                c(NA, NA, 0, 0, 0),
                tc
            )
        )
    )

    # it does nothing when the hc is complete and sum of the weights adds to 1
    expect_no_error(
        validate_graph_constraint(
            graph_constraint(
                c(1, 0, 0, 0, 0),
                tc
            )
        )
    )

    # error when hc is complete and the weights add up to more than 1
    expect_snapshot(error = TRUE, {
        validate_graph_constraint(
            new_graph_constraint(
                c(0.8, 0.3, 0, 0, 0),
                tc
            )
        )
    })

    # error - hc value greater than 1
    expect_snapshot(error = TRUE, {
        validate_graph_constraint(
            new_graph_constraint(
                c(NA, NA, 0, 0.2, 1.9),
                tc
            )
        )
    })

    # error picking up on a single NA value in hyp_constraints
    expect_snapshot(error = TRUE, {
        validate_graph_constraint(
            new_graph_constraint(
                c(NA, 0, 0, 0.2, 0),
                tc
            )
        )
    })

    # success: nothing flagged
    expect_snapshot(
        validate_graph_constraint(
            graph_constraint(
                c(NA, NA, 0, 0, 0),
                tc
            ),
            diagnose = TRUE
        )
    )

    # danger: all flagged + error as validate_hyp_constraint() calls
    # assert_hyp_constraint() # nolint
    expect_snapshot(error = TRUE, {
        validate_graph_constraint(
            new_graph_constraint(
                c(NA, 0, 0.9, 1.1, -0.1),
                tc
            ),
            diagnose = TRUE
        )
    })
})
