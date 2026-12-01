# individual validators --------------------------------------------------

## validate_hyp_weight_complete ------------------------------------------

test_that("validate_hyp_weight_complete passes", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 0)
    )

    result <- validate_hyp_weight_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_weight} does not contain missing values."
    )
})

test_that("validate_hyp_weight_complete fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 0, NA)
    )
    result <- validate_hyp_weight_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "{.arg hyp_weight} contains missing values."
    )
})

## validate_hyp_weight_gt1 -----------------------------------------------

test_that("validate_hyp_weight_gt1 passes", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 0)
    )
    result <- validate_hyp_weight_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_weight} values are less than or equal to {.field 1}."
    )
})

test_that("validate_hyp_weight_gt1 fails ", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 1.1)
    )
    result <- validate_hyp_weight_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_weight} values are greater than {.field 1}."
    )
})

test_that("validate_hyp_weight_gt1 with NAs passes", {
    # NAs are out-of-scope here - handled by `validate_hyp_weight_complete()`
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 0, NA)
    )
    result <- validate_hyp_weight_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_weight} values are greater than {.field 1}."
    )
})

test_that("validate_hyp_weight_gt1 with NAs passes", {
    # NAs are out-of-scope here - handled by `validate_hyp_weight_complete()`
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 0, NA)
    )
    result <- validate_hyp_weight_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg hyp_weight} values are greater than {.field 1}."
    )
})

test_that("validate_hyp_weight_gt1 with tolerance", {
    # fails when using the default tolerance
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 1.0001)
    )
    result <- validate_hyp_weight_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_weight} values are less than or equal to {.field 1}."
    )
})

test_that("validate_hyp_weight_gt1 with tolerance", {
    # fails when using the default tolerance
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 1.0001)
    )
    result <- validate_hyp_weight_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some `hyp_weight` values are greater than {.field 1}."
    )

    # passes when we allow it to be more permissive
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 1.0001),
        tolerance = 0.001
    )
    result <- validate_hyp_weight_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_weight} values are less than or equal to {.field 1}."
    )
})


## validate_hyp_weight_lt0 -----------------------------------------------

test_that("validate_hyp_weight_lt0 passes", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 0)
    )
    result <- validate_hyp_weight_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_weight} values are greater than or equal to {.field 0}."
    )
})

test_that("validate_hyp_weight_lt0 passes with NAs", {
    # NAs are out-of-scope for this check - they are handled by
    # `validate_hyp_weight_complete()`
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, 0, NA)
    )
    result <- validate_hyp_weight_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg hyp_weight} values are greater than or equal to {.field 0}."
    )
})

test_that("validate_hyp_weight_lt0 fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0, -0.1)
    )
    result <- validate_hyp_weight_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some `hyp_weight` values are less than {.field 0}."
    )
})


## validate_hyp_weight_sum -----------------------------------------------
test_that("validate_hyp_weight_sum passes", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0.2, 0.3, 0.4, 0.1)
    )
    result <- validate_hyp_weight_sum(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_weight} is {.field 1}."
    )
})

test_that("validate_hyp_weight_sum fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0, 0.2, 0.3, 0.4, 0)
    )
    result <- validate_hyp_weight_sum(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_weight} is not {.field 1}."
    )
})

test_that("validate_hyp_weight_sum with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        hyp_weight = c(0.0001, 0.2, 0.3, 0.4, 0.1)
    )
    result <- validate_hyp_weight_sum(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_weight} is not {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        hyp_weight = c(0.0001, 0.2, 0.3, 0.4, 0.1),
        tolerance = 0.0001
    )
    result <- validate_hyp_weight_sum(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The sum of {.arg hyp_weight} is {.field 1}."
    )
})


## validate_trans_matrix_square ------------------------------------------
test_that("validate_trans_matrix_square() passes for a square matrix", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_square(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} is square."
    )
})

test_that("validate_trans_matrix_square() fails for a non-square matrix", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 2)
    )

    result <- validate_trans_matrix_square(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} is not square."
    )
})

test_that("validate_trans_matrix_square() handles a single row or column", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 1, ncol = 1)
    )

    result <- validate_trans_matrix_square(mg)

    expect_true(result$passed)
})


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_trans_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

## validate_trans_matrix_complete ----------------------------------------

test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_trans_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

## validate_trans_matrix_complete ----------------------------------------
test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_trans_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

## validate_trans_matrix_complete ----------------------------------------

test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_trans_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

## validate_trans_matrix_complete ----------------------------------------
test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------
test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})


## validate_trans_matrix_complete ----------------------------------------
test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_trans_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

## validate_trans_matrix_complete ----------------------------------------
test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_trans_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

## validate_trans_matrix_complete ----------------------------------------

test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

test_that("validate_trans_matrix_diagonal() with NAs on the diagonal fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 0,
                0, 0, 0,
                0, 0, NA
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})

## validate_trans_matrix_complete ----------------------------------------
test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope here - handled by `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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


## validate_trans_matrix_diagonal ----------------------------------------
test_that("validate_trans_matrix_diagonal() passes with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All values on the {.arg trans_matrix} diagonal are {.field 0}."
    )
})


test_that("validate_trans_matrix_diagonal() fails when any diag values not 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0, 0.1
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some values on the {.arg trans_matrix} diagonal are not {.field 0}."
    )
})


## validate_trans_matrix_complete ----------------------------------------
test_that("validate_trans_matrix_complete passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "No {.arg trans_matrix} rows contain missing values."
    )
})

test_that("validate_trans_matrix_complete fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, NA, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_complete(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "One or more {.arg trans_matrix} rows contain missing values."
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 passes with NAs", {
    # NAs are out-of-scope for this check - they are handled by
    # `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

test_that("validate_trans_matrix_gt1 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )
})


test_that("validate_trans_matrix_gt1 with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are greater than {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1.0001,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_gt1(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} values are less than or equal to {.field 1}."
    )
})

## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 passes with NAs", {
    # NAs are out-of-scope for this check - they are handled by
    # `validate_trans_matrix_complete()`
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, NA,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        paste0(
            "All {.arg trans_matrix} values are greater than or equal to",
            " {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, -0.1, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_lt0(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "Some {.arg trans_matrix} values are less than {.field 0}."
    )
})


## validate_trans_matrix_row_sums ----------------------------------------
test_that("validate_trans_matrix_row_sums passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums fails", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0, 1,
                0.5, 0, 0.5,
                0.9, 0.2, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )
})

test_that("validate_trans_matrix_row_sums with tolerance", {
    # fails with the default tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        )
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        "At least one {.arg trans_matrix} row does not sum up to {.field 1}."
    )

    # passes with more permissive tolerance
    mg <- new_multigrain_graph(
        trans_matrix = matrix(
            c(
                0, 0.0001, 1,
                0.5, 0, 0.5,
                0.9, 0.1, 0
            ),
            nrow = 3,
            byrow = TRUE
        ),
        tolerance = 0.0001
    )

    result <- validate_trans_matrix_row_sums(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "All {.arg trans_matrix} rows sum up to {.field 1}."
    )
})


## validate_tm_consistency -----------------------------------------------
test_that("validate_tm_consistency passes", {
    mg <- new_multigrain_graph(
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_true(result$passed)
    expect_identical(
        result$message,
        "The {.arg trans_matrix} has {.field 3} rows and {.field 3} columns."
    )
})

test_that("validate_tm_consistency fails", {
    mg <- new_multigrain_graph(
        hyp_weight = c(0.1, 0.2, 0.7, 0),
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

    result <- validate_tm_consistency(mg)

    expect_s3_class(result, "tbl_df")
    expect_false(result$passed)
    expect_identical(
        result$message,
        paste0(
            "The {.arg trans_matrix} must have {.field 4} rows and {.field 4} ",
            "columns. It has 3 rows and 3 columns."
        )
    )
})


# global validator -------------------------------------------------------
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

# is_valid_multigrain_graph ----------------------------------------------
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
