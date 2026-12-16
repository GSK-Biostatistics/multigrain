# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)

# validate_matrix_square -------------------------------------------------
test_that("validate_matrix_square() works", {
    # a square matrix passes the validation
    expect_validation_pass(
        validate_matrix_square(
            matrix(0, nrow = 3, ncol = 3)
        )
    )

    # while a non-square one does not
    expect_validation_fail(
        validate_matrix_square(
            matrix(0, nrow = 3, ncol = 2)
        )
    )
})

test_that("validate_matrix_square() handles a single row or column", {
    expect_validation_pass(
        validate_matrix_square(
            matrix(0, nrow = 1, ncol = 1)
        )
    )
})


# validate_matrix_diagonal -----------------------------------------------

test_that("validate_matrix_diagonal() works ", {
    # passes with diag value 0
    expect_validation_pass(
        validate_matrix_diagonal(
            matrix(0, nrow = 3, ncol = 3)
        )
    )

    # fails when any diag values are not 0
    expect_validation_fail(
        validate_matrix_diagonal(
            matrix(
                c(
                    0,   0,   1,
                    0.5, 0, 0.5,
                    0.9, 0, 0.1
                ),
                nrow = 3,
                byrow = TRUE
            ),
            arg_name = "trans_matrix"
        )
    )
})

test_that("validate_matrix_diagonal() with NAs on the diagonal fails", {
    expect_validation_fail(
        validate_matrix_diagonal(
            matrix(
                c(
                    0, 0, 0,
                    0, 0, 0,
                    0, 0, NA
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )
})


# validate_matrix_dims ---------------------------------------------------

test_that("validate_matrix_dims works", {
    mg <- matrix(
        c(
            0, 0, 1,
            0.5, 0, 0.5,
            0.9, 0.1, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    expect_validation_pass(
        validate_matrix_dims(
            mg,
            m = 3,
            arg_name = "trans_matrix"
        )
    )

    expect_validation_fail(
        validate_matrix_dims(
            mg,
            m = 4,
            arg_name = "trans_matrix"
        )
    )
})


# validate_matrix_complete -----------------------------------------------
test_that("validate_matrix_complete works", {
    expect_validation_pass(
        validate_matrix_complete(
            matrix(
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

    expect_validation_fail(
        validate_matrix_complete(
            matrix(
                c(
                    0, NA, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )
})


# validate_matrix_upper_bound --------------------------------------------

test_that("validate_matrix_upper_bound works", {
    expect_validation_pass(
        validate_matrix_upper_bound(
            matrix(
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

    expect_validation_fail(
        validate_matrix_upper_bound(
            matrix(
                c(
                    0, 0, 1.1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )
})

test_that("validate_matrix_upper_bound passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_matrix_complete()`

    expect_validation_pass(
        validate_matrix_upper_bound(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, NA,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )
})


test_that("validate_matrix_upper_bound with tolerance", {
    mg <- matrix(
        c(
            0, 0, 1.0001,
            0.5, 0, 0.5,
            0.9, 0.1, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    # fails with the default tolerance
    expect_validation_fail(
        validate_matrix_upper_bound(mg)
    )

    # passes with more permissive tolerance
    expect_validation_pass(
        validate_matrix_upper_bound(
            mg,
            tolerance = 0.0001
        )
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

    # we produce the check directly with `validate_vec_upper_bound()`
    # without calling `validate_matrix_upper_bound()` since the latter
    # calls `aggregate_upper_bound_results()`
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

    agg_check_results <- aggregate_upper_bound_results(
        check_results,
        arg_name = "trans_constraint"
    )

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

    # we produce the check directly with `validate_vec_upper_bound()`
    # without calling `validate_matrix_upper_bound()` since the latter
    # calls `aggregate_upper_bound_results()`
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

    agg_check_results <- aggregate_upper_bound_results(
        check_results,
        arg_name = "trans_constraint"
    )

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
    check_results <- tibble::tibble(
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

    # we produce the check directly with `validate_vec_upper_bound()`
    # without calling `validate_matrix_upper_bound()` since the latter
    # calls `aggregate_upper_bound_results()`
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


# validate_matrix_non_negative -------------------------------------------

test_that("validate_matrix_non_negative works", {
    expect_validation_pass(
        validate_matrix_non_negative(
            matrix(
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

    expect_validation_fail(
        validate_matrix_non_negative(
            matrix(
                c(
                    0, -0.1, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
    )
})

test_that("validate_matrix_non_negative passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_matrix_complete()`
    expect_validation_pass(
        validate_matrix_non_negative(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, NA,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        )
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

    # we produce the check directly with `validate_vec_non_negative()`
    # without calling `validate_matrix_non_negative()`, since the latter
    # calls `aggregate_non_negative_results()`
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

    agg_check_results <- aggregate_non_negative_results(
        check_results,
        arg_name = "trans_constraint"
    )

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

    agg_check_results <- aggregate_non_negative_results(
        check_results,
        arg_name = "trans_constraint"
    )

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
    check_results <- tibble::tibble(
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

test_that("process_non_negative_results - some rows pass and some fail", {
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


# validate_matrix_row_sum ---------------------------------------

test_that("validate_matrix_row_sum works with complete rows", {
    # all checks pass
    expect_validation_pass(
        validate_matrix_row_sum(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, 0.5,
                    0.9, 0.1, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        ),
        check = "validate_complete_sum"
    )

    expect_validation_fail(
        validate_matrix_row_sum(
            matrix(
                c(
                    0, 0, 1,
                    0.5, 0, 0.5,
                    0.9, 0.2, 0
                ),
                nrow = 3,
                byrow = TRUE
            )
        ),
        check = "validate_complete_sum"
    )
})

test_that("validate_matrix_row_sum with tolerance", {
    mg <- matrix(
        c(
            0, 0.0001, 1,
            0.5, 0, 0.5,
            0.9, 0.1, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    # fails with the default tolerance
    expect_validation_fail(
        validate_matrix_row_sum(mg),
        check = "validate_complete_sum"
    )

    # passes with more permissive tolerance
    expect_validation_pass(
        validate_matrix_row_sum(
            mg,
            tolerance = 0.0001
        ),
        check = "validate_complete_sum"
    )
})


test_that("validate_matrix_row_sum works with incomplete rows", {
    expect_validation_pass(
        validate_matrix_row_sum(
            matrix(
                c(
                    0,   NA,  NA, 0.3,
                    0.5,  0, 0.4,  NA,
                    0.9, NA,   0,  NA,
                    0.6, NA,  NA,   0
                ),
                nrow = 4,
                byrow = TRUE
            )
        ),
        check = "validate_incomplete_sum"
    )

    expect_validation_fail(
        validate_matrix_row_sum(
            matrix(
                c(
                    0,   NA,  NA,   1, # this row fails - incomplete & sum is 1
                    0.5,  0, 0.4,  NA,
                    0.9, NA,   0,  NA,
                    0.6, NA,  NA,   0
                ),
                nrow = 4,
                byrow = TRUE
            )
        ),
        check = "validate_incomplete_sum"
    )
})

test_that("validate_matrix_row_sum with a mix of complete & incomplete rows", {
    # some rows fail and some pass validation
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

    expect_validation_fail(
        validate_matrix_row_sum(mg),
        check = c(
            "validate_complete_sum",
            "validate_incomplete_sum"
        )
    )

    mg <- matrix(
        c(
            0, 0.0001,   1,  0, # complete row - passes with relaxed tolerance
            0.5,    0, 0.5,  0, # complete row - passes
            0.9,  0.1,   0,  0, # complete row - passes as it sums to 1
            NA,    NA, 0.5,  0  # incomplete row - passes as sum < 1
        ),
        nrow = 4,
        byrow = TRUE
    )

    expect_validation_pass(
        validate_matrix_row_sum(
            mg,
            tolerance = 0.0001
        ),
        check = c(
            "validate_complete_sum",
            "validate_incomplete_sum"
        )
    )

    # all rows pass validation
    expect_validation_pass(
        validate_matrix_row_sum(
            matrix(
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
        ),
        check = c(
            "validate_incomplete_sum",
            "validate_complete_sum"
        )
    )

    # all rows fail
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

    # we produce the check directly with `validate_vec_sum()` without
    # calling `validate_matrix_row_sum()`, since the latter
    # calls `aggregate_row_sum_results()`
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

    agg_check_results <- aggregate_row_sum_results(
        check_results,
        arg_name = "trans_constraint"
    )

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

    # we produce the check directly with `validate_vec_sum()` without
    # calling `validate_matrix_row_sum()`, since the latter
    # calls `aggregate_row_sum_results()`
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

    agg_check_results <- aggregate_row_sum_results(
        check_results,
        arg_name = "trans_constraint"
    )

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

    # we produce the check directly with `validate_vec_sum()` without
    # calling `validate_matrix_row_sum()`, since the latter
    # calls `aggregate_row_sum_results()`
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
