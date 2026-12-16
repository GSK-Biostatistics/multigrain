test_that("vec_values_to_string", {
    expect_identical(
        vec_values_to_string(1:5),
        "[1, 2, 3, 4, 5]"
    )

    expect_identical(
        vec_values_to_string(c(0.0000434, 0.4323728328, 0.547583953)),
        "[0.00..., 0.43..., 0.54...]"
    )
})


# summarise_check_results -------------------------------------------------

test_that("summarise_check_results() collapses per-row results into one row", {
    results_df <- tibble::tibble(
        check = "validate_upper_bound",
        passed = c(TRUE, TRUE, TRUE)
    )

    agg_results <- summarise_check_results(
        results_df,
        msg_pass = "all good",
        msg_fail = "not good"
    )

    expect_identical(nrow(agg_results), 1L)
    expect_true(all_passed(agg_results))
    expect_identical(agg_results$message, "all good")
    expect_false(agg_results$is_detail)
})

test_that("summarise_check_results() uses msg_fail when any row fails", {
    results_df <- tibble::tibble(
        check = "validate_upper_bound",
        passed = c(TRUE, FALSE, TRUE)
    )

    agg_results <- summarise_check_results(
        results_df,
        msg_pass = "all good",
        msg_fail = "not good"
    )

    expect_identical(nrow(agg_results), 1L)
    expect_false(all_passed(agg_results))
    expect_identical(agg_results$message, "not good")
})

test_that("summarise_check_results() produces one row per unique check", {
    results_df <- tibble::tibble(
        check = c("validate_complete_sum", "validate_incomplete_sum"),
        passed = c(TRUE, FALSE)
    )

    agg_results <- summarise_check_results(
        results_df,
        msg_pass = "all good",
        msg_fail = "not good"
    )

    expect_identical(nrow(agg_results), 2L)
    expect_identical(agg_results$passed, c(TRUE, FALSE))
    expect_identical(agg_results$message, c("all good", "not good"))
})

test_that("summarise_check_results() returns a validation_status object", {
    results_df <- tibble::tibble(
        check = "validate_upper_bound",
        passed = TRUE
    )

    agg_results <- summarise_check_results(
        results_df,
        msg_pass = "all good",
        msg_fail = "not good"
    )

    expect_s3_class(agg_results, "validation_status")
})


# combine_check_results -----------------------------------------------------

test_that("combine_check_results() puts the summary row before detail rows", {
    results_df <- tibble::tibble(
        id = c("1", "2"),
        check = "validate_upper_bound",
        passed = c(TRUE, TRUE),
        message = c("row 1", "row 2"),
        is_detail = TRUE
    )

    agg_results_df <- tibble::tibble(
        check = "validate_upper_bound",
        passed = TRUE,
        message = "summary",
        is_detail = FALSE
    )

    combined <- combine_check_results(results_df, agg_results_df)

    expect_identical(nrow(combined), 3L)
    expect_identical(
        combined$message,
        c("summary", "row 1", "row 2")
    )
})

test_that("combine_check_results() orders each check's summary before its own rows", {
    # mimics `process_row_sum_results()`'s aggregation step: multiple checks,
    # each
    # with its own row-level results and its own summary row
    results_df <- tibble::tibble(
        id = c("1", "2", "3"),
        check = c(
            "validate_complete_sum",
            "validate_incomplete_sum",
            "validate_complete_sum"
        ),
        passed = c(TRUE, FALSE, TRUE),
        message = c("row 1", "row 2", "row 3"),
        is_detail = TRUE
    )

    agg_results_df <- tibble::tibble(
        check = c("validate_complete_sum", "validate_incomplete_sum"),
        passed = c(TRUE, FALSE),
        message = c("complete summary", "incomplete summary"),
        is_detail = FALSE
    )

    combined <- combine_check_results(results_df, agg_results_df)

    expect_identical(nrow(combined), 5L)
    expect_identical(
        combined$message,
        c("complete summary", "row 1", "row 3", "incomplete summary", "row 2")
    )
})

test_that("combine_check_results() returns a validation_status object", {
    results_df <- tibble::tibble(
        id = "1",
        check = "validate_upper_bound",
        passed = TRUE,
        message = "row 1",
        is_detail = TRUE
    )

    agg_results_df <- tibble::tibble(
        check = "validate_upper_bound",
        passed = TRUE,
        message = "summary",
        is_detail = FALSE
    )

    combined <- combine_check_results(results_df, agg_results_df)

    expect_s3_class(combined, "validation_status")
})
