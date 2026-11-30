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
