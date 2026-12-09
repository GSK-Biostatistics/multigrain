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

test_that("aggregate_row_sum_results", {
    check_results_df <- tibble::tibble(
        check = c("vec_complete_sum", "vec_complete_sum", "vec_complete_sum"),
        passed = c(TRUE, TRUE, TRUE),
        message = c(
            "Row 1: {.emph complete} row with a sum equal to {.field 1}.",
            "Row 2: {.emph complete} row with a sum equal to {.field 1}.",
            "Row 3: {.emph complete} row with a sum equal to {.field 1}."
        )
    )

    expect_identical(
        nrow(aggregate_row_sum_results(check_results_df)),
        1L
    )

    expect_snapshot(
        aggregate_row_sum_results(check_results_df)
    )

    # nolint start: line_length_linter
    results_df <- tibble::tibble(
        check = c(
            "vec_complete_sum",
            "vec_complete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum"
        ),
        passed = c(FALSE, TRUE, FALSE, TRUE),
        message = c(
            "Row 1: {.emph complete} row with a sum not equal to {.field 1}.",
            "Row 2: {.emph complete} row with a sum equal to {.field 1}.",
            "Row 3: {.emph incomplete} row with a sum greater than or equal to {.field 1}.",
            "Row 4: {.emph incomplete} row with a sum less than {.field 1}."
        )
    )
    # nolint end

    # the aggregation returns one row per validation type (complete and
    # incomplete)
    expect_identical(
        nrow(aggregate_row_sum_results(results_df)),
        2L
    )

    expect_snapshot(
        aggregate_row_sum_results(results_df)
    )
})

test_that("process_row_sum_results", {
    check_results_df <- tibble::tibble(
        check = c("vec_complete_sum", "vec_complete_sum", "vec_complete_sum"),
        passed = c(TRUE, TRUE, TRUE),
        message = c(
            "Row 1: {.emph complete} row with a sum equal to {.field 1}.",
            "Row 2: {.emph complete} row with a sum equal to {.field 1}.",
            "Row 3: {.emph complete} row with a sum equal to {.field 1}."
        )
    )

    # processing is appending the aggregation result to the input tibble (with
    # some reordering)
    # no reordering when there is a single check type (complete in this case)
    expect_identical(
        process_row_sum_results(check_results_df),
        dplyr::bind_rows(
            aggregate_row_sum_results(check_results_df),
            check_results_df
        )
    )

    # nolint start: line_length_linter
    results_df <- tibble::tibble(
        check = c(
            "vec_complete_sum",
            "vec_complete_sum",
            "vec_incomplete_sum",
            "vec_incomplete_sum"
        ),
        passed = c(FALSE, TRUE, FALSE, TRUE),
        message = c(
            "Row 1: {.emph complete} row with a sum not equal to {.field 1}.",
            "Row 2: {.emph complete} row with a sum equal to {.field 1}.",
            "Row 3: {.emph incomplete} row with a sum greater than or equal to {.field 1}.",
            "Row 4: {.emph incomplete} row with a sum less than {.field 1}."
        )
    )
    # nolint end

    expect_identical(
        process_row_sum_results(results_df),
        dplyr::bind_rows(
            aggregate_row_sum_results(results_df),
            results_df
        ) |>
            dplyr::arrange(check)
    )
})
