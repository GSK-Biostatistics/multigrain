# returns TRUE for a valid 3x3 graph

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 0.5, 0.5] all values are less than or equal to 1.
        * Row 2: [0.3, 0, 0.7] all values are less than or equal to 1.
        * Row 3: [0.6, 0.4, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 0.5, 0.5] all values are greater than or equal to 0.
        * Row 2: [0.3, 0, 0.7] all values are greater than or equal to 0.
        * Row 3: [0.6, 0.4, 0] all values are greater than or equal to 0.
      v All complete `trans_matrix` rows sum up to 1.
        * Row 1: [0, 0.5, 0.5] has a sum of 1.
        * Row 2: [0.3, 0, 0.7] has a sum of 1.
        * Row 3: [0.6, 0.4, 0] has a sum of 1.

# trans_matrix must be square

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      x `trans_matrix` is not a square matrix.
      x `trans_matrix` must have 2 rows and 2 columns. It has 2 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 0, 0] all values are less than or equal to 1.
        * Row 2: [0, 0, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 0, 0] all values are greater than or equal to 0.
        * Row 2: [0, 0, 0] all values are greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0, 0, 0] has a sum of 0.
        * Row 2: [0, 0, 0] has a sum of 0.

# hyp_weight length must match matrix dimension

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      x `trans_matrix` must have 3 rows and 3 columns. It has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 1] all values are less than or equal to 1.
        * Row 2: [1, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1] all values are greater than or equal to 0.
        * Row 2: [1, 0] all values are greater than or equal to 0.
      v All complete `trans_matrix` rows sum up to 1.
        * Row 1: [0, 1] has a sum of 1.
        * Row 2: [1, 0] has a sum of 1.

# diagonal entries of trans_matrix must be zero

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      x One or more values on the `trans_matrix` diagonal are not 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0.1, 0.9] all values are less than or equal to 1.
        * Row 2: [0.9, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0.1, 0.9] all values are greater than or equal to 0.
        * Row 2: [0.9, 0] all values are greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0.1, 0.9] has a sum of 1.
        * Row 2: [0.9, 0] has a sum of 0.9.

# hyp_weight elements must lie in [0, 1]

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      x One or more `hyp_weight` values are greater than 1.
      x One or more `hyp_weight` values are less than 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 1] all values are less than or equal to 1.
        * Row 2: [1, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1] all values are greater than or equal to 0.
        * Row 2: [1, 0] all values are greater than or equal to 0.
      v All complete `trans_matrix` rows sum up to 1.
        * Row 1: [0, 1] has a sum of 1.
        * Row 2: [1, 0] has a sum of 1.

# trans_matrix elements must lie in [0, 1]

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      x One or more `trans_matrix` values are greater than 1.
        * Row 1: [0, 1.1] has 1 value greater than 1: 1.1.
        * Row 2: [0.9, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1.1] all values are greater than or equal to 0.
        * Row 2: [0.9, 0] all values are greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0, 1.1] has a sum of 1.1.
        * Row 2: [0.9, 0] has a sum of 0.9.

# hyp_weight must sum to 1 within tolerance

    Code
      valid <- is_graph_valid(hyp_weight_bad, trans_matrix, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      x `hyp_weight` is complete and does not sum up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 1] all values are less than or equal to 1.
        * Row 2: [1, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1] all values are greater than or equal to 0.
        * Row 2: [1, 0] all values are greater than or equal to 0.
      v All complete `trans_matrix` rows sum up to 1.
        * Row 1: [0, 1] has a sum of 1.
        * Row 2: [1, 0] has a sum of 1.

# row sums must be 1 when sum_to_one_constraint = TRUE

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = TRUE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 1] all values are less than or equal to 1.
        * Row 2: [0.8, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1] all values are greater than or equal to 0.
        * Row 2: [0.8, 0] all values are greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0, 1] has a sum of 1.
        * Row 2: [0.8, 0] has a sum of 0.8.

# row sums can differ from 1 when sum_to_one_constraint = FALSE

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = FALSE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 2 rows and 2 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 1] all values are less than or equal to 1.
        * Row 2: [0, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1] all values are greater than or equal to 0.
        * Row 2: [0, 0] all values are greater than or equal to 0.

# works for a valid fixed-sequence style graph

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = FALSE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 1, 0] all values are less than or equal to 1.
        * Row 2: [0, 0, 1] all values are less than or equal to 1.
        * Row 3: [0, 0, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1, 0] all values are greater than or equal to 0.
        * Row 2: [0, 0, 1] all values are greater than or equal to 0.
        * Row 3: [0, 0, 0] all values are greater than or equal to 0.

---

    Code
      valid <- is_graph_valid(hyp_weight, trans_matrix, sum_to_one_constraint = TRUE,
        verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` values are less than or equal to 1.
        * Row 1: [0, 1, 0] all values are less than or equal to 1.
        * Row 2: [0, 0, 1] all values are less than or equal to 1.
        * Row 3: [0, 0, 0] all values are less than or equal to 1.
      v All `trans_matrix` values are greater than or equal to 0.
        * Row 1: [0, 1, 0] all values are greater than or equal to 0.
        * Row 2: [0, 0, 1] all values are greater than or equal to 0.
        * Row 3: [0, 0, 0] all values are greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0, 1, 0] has a sum of 1.
        * Row 2: [0, 0, 1] has a sum of 1.
        * Row 3: [0, 0, 0] has a sum of 0.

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

