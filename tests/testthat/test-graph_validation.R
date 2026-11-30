# individual validators --------------------------------------------------

## validate_trans_matrix_square ------------------------------------------
test_that("validate_trans_matrix_square() passes for a square matrix", {
    x <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_square(x)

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
    x <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 2)
    )

    result <- validate_trans_matrix_square(x)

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
    x <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 1, ncol = 1)
    )

    result <- validate_trans_matrix_square(x)

    expect_true(result$passed)
})


## validate_trans_matrix_diagonal ----------------------------------------

test_that("validate_trans_matrix_diagonal() with diag value 0", {
    x <- new_multigrain_graph(
        trans_matrix = matrix(0, nrow = 3, ncol = 3)
    )

    result <- validate_trans_matrix_diagonal(x)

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
    x <- new_multigrain_graph(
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

    result <- validate_trans_matrix_diagonal(x)

    expect_equal(
        result,
        list(
            check = "trans_matrix_diagonal",
            passed = FALSE,
            message = "Some values on the transition matrix diagonal are not {.field 0}."
        )
    )
})
