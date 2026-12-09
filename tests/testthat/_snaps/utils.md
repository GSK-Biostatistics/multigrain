# returns TRUE for a valid 3x3 graph

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      v All complete row sums are equal to 1.
      v Row 1: complete row with a sum equal to 1.
      v Row 2: complete row with a sum equal to 1.
      v Row 3: complete row with a sum equal to 1.

# trans_matrix must be square

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      x `trans_matrix` is not a square matrix.
      x The `trans_matrix` must have 2 rows and 2 columns. It has 2 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      x Some complete row sums are not equal to 1.
      x Row 1: complete row with a sum not equal to 1.
      x Row 2: complete row with a sum not equal to 1.

# hyp_weight length must match matrix dimension

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      x The `trans_matrix` must have 3 rows and 3 columns. It has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      v All complete row sums are equal to 1.
      v Row 1: complete row with a sum equal to 1.
      v Row 2: complete row with a sum equal to 1.

# diagonal entries of trans_matrix must be zero

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      x Some values on the `trans_matrix` diagonal are not 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      x Some complete row sums are not equal to 1.
      v Row 1: complete row with a sum equal to 1.
      x Row 2: complete row with a sum not equal to 1.

# hyp_weight elements must lie in [0, 1]

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      x Some `hyp_weight` values are greater than 1.
      x Some `hyp_weight` values are less than 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      v All complete row sums are equal to 1.
      v Row 1: complete row with a sum equal to 1.
      v Row 2: complete row with a sum equal to 1.

# trans_matrix elements must lie in [0, 1]

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      x Some `trans_matrix` values are greater than 1.
      v All `trans_matrix` values are greater than or equal to 0.
      x Some complete row sums are not equal to 1.
      x Row 1: complete row with a sum not equal to 1.
      x Row 2: complete row with a sum not equal to 1.

# hyp_weight must sum to 1 within tolerance

    Code
      valid <- is_graph_valid(hyp_weight_bad, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      x The sum of the complete `hyp_weight` is not equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      v All complete row sums are equal to 1.
      v Row 1: complete row with a sum equal to 1.
      v Row 2: complete row with a sum equal to 1.

# row sums must be 1 when sum_to_one_constraint = TRUE

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = TRUE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      x Some complete row sums are not equal to 1.
      v Row 1: complete row with a sum equal to 1.
      x Row 2: complete row with a sum not equal to 1.

# row sums can differ from 1 when sum_to_one_constraint = FALSE

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = FALSE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.

# works for a valid fixed-sequence style graph

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = FALSE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.

---

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = TRUE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of the complete `hyp_weight` is equal to 1.
      v `trans_matrix` is a square matrix.
      v The `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
      x Some complete row sums are not equal to 1.
      v Row 1: complete row with a sum equal to 1.
      v Row 2: complete row with a sum equal to 1.
      x Row 3: complete row with a sum not equal to 1.

# bullets_with_header

    Code
      bullets_with_header("foo", list(x = 1, y = 2))
    Output
      foo
      * x: 1
      * y: 2

---

    Code
      bullets_with_header("foo", list())
    Output
      NULL

# normalise_sum complains when anything is passed via `...`

    Code
      normalise_sum(x, 1L)
    Condition
      Error in `normalise_sum()`:
      ! `...` must be empty.
      x Problematic argument:
      * ..1 = 1L
      i Did you forget to name an argument?

