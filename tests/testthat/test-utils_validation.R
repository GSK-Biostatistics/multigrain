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

    # we produce the check directly with `validate_vec_sum()` - i.e. without
    # calling `validate_matrix_row_sum()`, since the latter calls
    # `aggregate_row_sum_results()`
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

    # we produce the check directly with `validate_vec_sum()` - i.e. without
    # calling `validate_matrix_row_sum()`, since the latter calls
    # `aggregate_row_sum_results()`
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

    # we produce the check directly with `validate_vec_sum()` - i.e. without
    # calling `validate_matrix_row_sum()`, since the latter calls
    # `aggregate_row_sum_results()`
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


# aggregate_upper_bound_results ------------------------------------------

test_that("aggregate_upper_bound_results - all rows pass validation", {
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

    # we produce the check directly with `validate_vec_upper_bound()` - i.e.
    # without calling `validate_matrix_upper_bound()` since the latter calls
    # `aggregate_upper_bound_results()`
    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_upper_bound(
                    x,
                    arg_name = "trans_constraint",
                    row_num = idx
                )
            }
        ) |>
        purrr::list_rbind()

    agg_check_results <- aggregate_upper_bound_results(check_results)

    expect_identical(
        nrow(agg_check_results),
        1L
    )

    expect_true(all_passed(agg_check_results))

    expect_snapshot(
        tibble::as_tibble(agg_check_results)
    )

    expect_snapshot(
        print(agg_check_results)
    )
})

test_that("aggregate_upper_bound_results - some rows fail validation", {
    mg <- matrix(
        c(
            0,   0, 0.8,  NA,  NA,
            0,   0, 0.4, 1.2, 0.5,
            0, 0.4,   0, 0.6,   0,
            0,   0,   0,   0,   1,
            0,   0,  NA,  NA,   0
        ),
        nrow = 5,
        byrow = TRUE
    )

    # we produce the check directly with `validate_vec_upper_bound()` - i.e.
    # without calling `validate_matrix_upper_bound()` since the latter calls
    # `aggregate_upper_bound_results()`
    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_upper_bound(
                    x,
                    arg_name = "trans_constraint",
                    row_num = idx
                )
            }
        ) |>
        purrr::list_rbind()

    agg_check_results <- aggregate_upper_bound_results(check_results)

    expect_identical(
        nrow(agg_check_results),
        1L
    )

    expect_false(all_passed(agg_check_results))

    expect_snapshot(
        tibble::as_tibble(agg_check_results)
    )

    expect_snapshot(
        print(agg_check_results)
    )
})


test_that("aggregate_upper_bound_results - respects arg_name in message", {
    check_results <- data.frame(
        check = "vec_non_negative",
        passed = FALSE
    )

    agg_check_results <- aggregate_upper_bound_results(
        check_results,
        arg_name = "trans_matrix"
    )

    expect_identical(
        agg_check_results$message,
        "One or more `trans_matrix` values are greater than 1."
    )
})


# process_upper_bound_results ---------------------------------------------

test_that("process_upper_bound_results - some rows pass and some fail", {
    mg <- matrix(
        c(
            0,   0, 0.8,  NA,  NA,
            0,   0, 0.4, 1.2, 0.5,
            0, 0.4,   0, 0.6,   0,
            0,   0,   0,   0,   1,
            0,   0,  NA,  NA,   0
        ),
        nrow = 5,
        byrow = TRUE
    )

    # we produce the check directly with `validate_vec_upper_bound()` - i.e.
    # without calling `validate_matrix_upper_bound()` since the latter calls
    # `aggregate_upper_bound_results()`
    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_upper_bound(
                    x,
                    arg_name = "trans_constraint",
                    row_num = idx
                )
            }
        ) |>
        dplyr::bind_rows(.id = "id")

    processed_check_results <- process_upper_bound_results(
        check_results,
        arg_name = "trans_constraint"
    )

    expect_identical(
        nrow(processed_check_results),
        6L
    )

    expect_false(all_passed(processed_check_results))

    expect_snapshot(
        tibble::as_tibble(processed_check_results)
    )

    expect_snapshot(
        print(processed_check_results)
    )
})


# aggregate_non_negative_results -------------------------------------------

test_that("aggregate_non_negative_results - all rows pass validation", {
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

    # we produce the check directly with `validate_vec_non_negative()` - i.e.
    # without calling `validate_matrix_non_negative()`, since the latter calls
    # `aggregate_non_negative_results()`
    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_non_negative(
                    x,
                    arg_name = "trans_constraint",
                    row_num = idx
                )
            }
        ) |>
        purrr::list_rbind()

    agg_check_results <- aggregate_non_negative_results(check_results)

    expect_identical(
        nrow(agg_check_results),
        1L
    )

    expect_true(all_passed(agg_check_results))

    expect_snapshot(
        tibble::as_tibble(agg_check_results)
    )

    expect_snapshot(
        print(agg_check_results)
    )
})

test_that("aggregate_non_negative_results - some rows fail validation", {
    mg <- matrix(
        c(
            0,   0, 0.8,   NA,  NA,
            0,   0, 0.4, -0.2, 0.5,
            0, 0.4,   0,  0.6,   0,
            0,   0,   0,    0,   1,
            0,   0,  NA,   NA,   0
        ),
        nrow = 5,
        byrow = TRUE
    )

    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_non_negative(
                    x,
                    arg_name = "trans_constraint",
                    row_num = idx
                )
            }
        ) |>
        purrr::list_rbind()

    agg_check_results <- aggregate_non_negative_results(check_results)

    expect_identical(
        nrow(agg_check_results),
        1L
    )

    expect_false(all_passed(agg_check_results))

    expect_snapshot(
        tibble::as_tibble(agg_check_results)
    )

    expect_snapshot(
        print(agg_check_results)
    )
})

test_that("aggregate_non_negative_results - respects arg_name in message", {
    check_results <- data.frame(
        check = "vec_non_negative",
        passed = FALSE
    )

    agg_check_results <- aggregate_non_negative_results(
        check_results,
        arg_name = "trans_matrix"
    )

    expect_identical(
        agg_check_results$message,
        "One or more `trans_matrix` values are less than 0."
    )
})


# process_non_negative_results ---------------------------------------------

test_that("process_non_negative_results - some rows pass and some fail validation", {
    mg <- matrix(
        c(
            0,   0, 0.8,   NA,  NA,
            0,   0, 0.4, -0.2, 0.5,
            0, 0.4,   0,  0.6,   0,
            0,   0,   0,    0,   1,
            0,   0,  NA,   NA,   0
        ),
        nrow = 5,
        byrow = TRUE
    )

    check_results <- mg |>
        pull_rows() |>
        purrr::imap(
            \(x, idx) {
                validate_vec_non_negative(
                    x,
                    arg_name = "trans_constraint",
                    row_num = idx
                )
            }
        ) |>
        dplyr::bind_rows(.id = "id")

    processed_check_results <- process_non_negative_results(
        check_results,
        arg_name = "trans_constraint"
    )

    expect_identical(
        nrow(processed_check_results),
        6L
    )

    expect_false(all_passed(processed_check_results))

    expect_snapshot(
        tibble::as_tibble(processed_check_results)
    )

    expect_snapshot(
        print(processed_check_results)
    )
})
