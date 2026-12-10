# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)

test_that("print_validation_status works", {
    status <- tibble::tibble(
        check = c("a", "b", "c"),
        passed = c(TRUE, FALSE, FALSE),
        message = c("ok", "not ok", "another one bites the dust")
    )

    expect_snapshot(
        print_validation_status(status)
    )
})

test_that("print_validation_status indents detail rows", {
    status <- tibble::tibble(
        passed = c(TRUE, FALSE, TRUE),
        message = c(
            "Overall check passed",
            "Row 1: failed something",
            "Row 2: ok"
        )
    )

    expect_snapshot(
        print_validation_status(status)
    )
})

test_that("check_result_tibble", {
    expect_identical(
        check_result_tibble(
            check = c("a", "b", "c"),
            passed = c(TRUE, FALSE, FALSE),
            message = c("ok", "not ok", "another one bites the dust")
        ),
        tibble::tibble(
            check = c("a", "b", "c"),
            passed = c(TRUE, FALSE, FALSE),
            message = c("ok", "not ok", "another one bites the dust")
        )
    )

    result <- check_result_tibble(
        check = "foo",
        passed = TRUE,
        message = "not ok"
    )

    expect_s3_class(result, "tbl_df")
})

test_that("extract_row_num", {
    expect_identical(extract_row_num("Row 2: foo"), 2L)
    expect_identical(extract_row_num("Row 3: foo"), 3L)
})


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
        agg_check_results
    )

    expect_snapshot(
        print_validation_status(agg_check_results)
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
        agg_check_results
    )

    expect_snapshot(
        print_validation_status(agg_check_results)
    )
})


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
        purrr::list_rbind()

    processed_check_results <- process_row_sum_results(
        check_results,
        arg_name = "trans_constraint"
    )

    expect_identical(
        nrow(processed_check_results),
        7L
    )

    expect_snapshot(
        processed_check_results
    )

    expect_snapshot(
        print_validation_status(processed_check_results)
    )
})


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

    processed_check_results <- process_row_sum_results(
        check_results,
        arg_name = "trans_constraint"
    )

    expect_identical(
        nrow(processed_check_results),
        6L
    )

    expect_snapshot(
        processed_check_results
    )

    expect_snapshot(
        print_validation_status(processed_check_results)
    )
})

# vec_values_to_string ---------------------------------------------------

test_that("vec_values_to_string", {
    expect_identical(
        vec_values_to_string(1:10),
        "[1, 2, 3, 4, 5, 6, 7, 8, 9, 10]"
    )
})
