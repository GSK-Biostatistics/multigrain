# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)


# aggregate_row_sum_results ----------------------------------------------

test_that("aggregate_row_sum_results - all rows fail validation", {
    mg <- matrix(
        c(
            0, 0.0001,   1,  0, # complete row - fails with default tolerance
            0.5,    0, 0.5,  0, # complete row - passes
            0.9,  0.1,   0, NA, # incomplete row - fails as it sums to 1
            NA,    NA, 0.5,  0  # incomplete row - passes as sum < 1
        ),
        nrow = 4,
        byrow = TRUE
    )

    # we produce them without validate_matrix_row_sum() since
    # aggregate_row_sum_results() is used inside it
    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_sum(
                    x,
                    arg_name = "trans_constraint",

                    row_num = idx
                )
            }
        ) |>
        purrr::list_rbind()

    agg_check_results <- aggregate_row_sum_results(check_results)

    expect_identical(
        nrow(agg_check_results),
        2L
    )

    expect_snapshot(
        tibble::as_tibble(agg_check_results)
    )

    expect_snapshot(
        print(agg_check_results)
    )
})

test_that("aggregate_row_sum_results - all rows pass validation", {
    mg <- matrix(
        c(
            0,   0, 0.8,  NA,  NA,
            0,   0, 0.4, 0.1, 0.5,
            0, 0.4,   0, 0.6,   0,
            0,   0,   0,   0,   1,
            0,   0,  NA,  NA,   0
        ),
        nrow = 5,
        byrow = TRUE
    )

    # we produce them without validate_matrix_row_sum() since
    # aggregate_row_sum_results() is used inside it
    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_sum(
                    x,
                    arg_name = "trans_constraint",

                    row_num = idx
                )
            }
        ) |>
        purrr::list_rbind()

    agg_check_results <- aggregate_row_sum_results(check_results)

    expect_identical(
        nrow(agg_check_results),
        2L
    )

    expect_snapshot(
        tibble::as_tibble(agg_check_results)
    )

    expect_snapshot(
        print(agg_check_results)
    )
})


# process_row_sum_results ------------------------------------------------

# process_row_sum_results ------------------------------------------------

test_that("process_row_sum_results - some rows pass and some fail validation", {
    mg <- matrix(
        c(
            0,   0, 0.8,  NA,  NA,
            0,   0, 0.4, 0.2, 0.5,
            0, 0.4,   0, 0.6,   0,
            0,   0,   0,   0,   1,
            0, 0.9, NA,  NA,   0
        ),
        nrow = 5,
        byrow = TRUE
    )

    # we produce them without validate_matrix_row_sum() since
    # aggregate_row_sum_results() is used inside it
    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_sum(
                    x,
                    arg_name = "trans_constraint",

                    row_num = idx
                )
            }
        ) |>
        dplyr::bind_rows(.id = "id")

    processed_check_results <- process_row_sum_results(
        check_results,
        arg_name = "trans_constraint"
    )

    expect_identical(
        nrow(processed_check_results),
        7L
    )

    expect_snapshot(
        tibble::as_tibble(processed_check_results)
    )

    expect_snapshot(
        print(processed_check_results)
    )
})
