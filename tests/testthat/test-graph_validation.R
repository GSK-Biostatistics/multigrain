# individual validators --------------------------------------------------

## validate_trans_matrix_square ------------------------------------------
test_that("validate_trans_matrix_square() passes for a square matrix", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_square(mg)

    expect_equal(
        result,
        list(
            check = "trans_matrix_square",
            passed = TRUE,
            message = "The transition matrix is square."
        )
    )
})

test_that("validate_trans_matrix_square() fails for a non-square matrix", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 2)
    )

    result <- validate_trans_matrix_square(mg)

    expect_equal(
        result,
        list(
            check = "trans_matrix_square",
            passed = FALSE,
            message = "The transition matrix is not square."
        )
    )
})

test_that("validate_trans_matrix_square() handles a single row/column matrix", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 1, ncol = 1)
    )

    result <- validate_trans_matrix_square(mg)

    expect_true(result$passed)
})


## validate_trans_matrix_diagonal ----------------------------------------
test_that("validate_trans_matrix_diagonal() with diag value 0", {
    mg <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(mg)

    expect_equal(
        result,
        list(
            check = "trans_matrix_diagonal",
            passed = TRUE,
            message = "All values on the transition matrix diagonal are {.field 0}."
        )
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

    expect_equal(
        result,
        list(
            check = "trans_matrix_diagonal",
            passed = FALSE,
            message = "Some values on the transition matrix diagonal are not {.field 0}."
        )
    )
})


## validate_trans_matrix_complete ----------------------------------------
test_that("validate_trans_matrix_complete works", {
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

    expect_equal(
        result,
        list(
            check = "trans_matrix_complete",
            passed = TRUE,
            message = "No transition matrix rows contain missing values."
        )
    )
})

test_that("validate_trans_matrix_complete complains", {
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

    expect_equal(
        result,
        list(
            check = "trans_matrix_complete",
            passed = FALSE,
            message = "One or more transition matrix rows contain missing values."
        )
    )
})


## validate_trans_matrix_gt1 ---------------------------------------------
test_that("validate_trans_matrix_gt1 works", {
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

    expect_equal(
        result,
        list(
            check = "trans_matrix_gt1",
            passed = TRUE,
            message = "All transition matrix values are less than or equal to {.field 1} (within tolerance)."
        )
    )
})

# TODO tolerance?

test_that("validate_trans_matrix_gt1 complains", {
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

    expect_equal(
        result,
        list(
            check = "trans_matrix_gt1",
            passed = FALSE,
            message = "Some transition matrix values are greater than {.field 1}."
        )
    )
})


## validate_trans_matrix_lt0 ---------------------------------------------
test_that("validate_trans_matrix_lt0 works", {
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

    expect_equal(
        result,
        list(
            check = "trans_matrix_lt0",
            passed = TRUE,
            message = "All transition matrix values are greater than or equal to {.field 0}."
        )
    )
})

test_that("validate_trans_matrix_lt0 complains", {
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

    expect_equal(
        result,
        list(
            check = "trans_matrix_lt0",
            passed = FALSE,
            message = "Some transition matrix values are less than {.field 0}."
        )
    )
})
