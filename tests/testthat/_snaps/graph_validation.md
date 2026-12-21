# validate_multigrain_graph passes

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7),
      trans_matrix = matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.1, 0), nrow = 3, byrow = TRUE)),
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
      v All `trans_matrix` rows have values less than or equal to 1.
      v All `trans_matrix` rows have values greater than or equal to 0.
      v All complete `trans_matrix` rows sum up to 1.
    Output
      <multigrain_graph>
      Hypothesis weights:
      [1] 0.1 0.2 0.7
      
      Transition matrix:
           [,1] [,2] [,3]
      [1,]  0.0  0.0  1.0
      [2,]  0.5  0.0  0.5
      [3,]  0.9  0.1  0.0

# validate_multigrain_graph fails

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)))
    Message
      x `hyp_weight` is complete and does not sum up to 1.
      x `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      x One or more `trans_matrix` rows have values greater than 1.
        * Row 1: [0, 0, 1.1] has 1 value greater than 1: 1.1.
      x One or more `trans_matrix` rows have negative values.
        * Row 3: [0.9, -0.1, 0] has 1 value less than 0: -0.1.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0, 0, 1.1] has a sum of 1.1.
        * Row 3: [0.9, -0.1, 0] has a sum of 0.8.
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)), verbose = "info")
    Message
      x `hyp_weight` is complete and does not sum up to 1.
      x `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      x One or more `trans_matrix` rows have values greater than 1.
        * Row 1: [0, 0, 1.1] has 1 value greater than 1: 1.1.
      x One or more `trans_matrix` rows have negative values.
        * Row 3: [0.9, -0.1, 0] has 1 value less than 0: -0.1.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0, 0, 1.1] has a sum of 1.1.
        * Row 3: [0.9, -0.1, 0] has a sum of 0.8.
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)), verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      x `hyp_weight` is complete and does not sum up to 1.
      v `trans_matrix` is a square matrix.
      x `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      x One or more `trans_matrix` rows have values greater than 1.
        * Row 1: [0, 0, 1.1] has 1 value greater than 1: 1.1.
      x One or more `trans_matrix` rows have negative values.
        * Row 3: [0.9, -0.1, 0] has 1 value less than 0: -0.1.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 1: [0, 0, 1.1] has a sum of 1.1.
        * Row 3: [0.9, -0.1, 0] has a sum of 0.8.
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.

# validate_multigrain_graph with sum_to_one_constraint

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7),
      trans_matrix = matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0, 0), nrow = 3, byrow = TRUE)),
      sum_to_one_constraint = FALSE, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` rows have values less than or equal to 1.
      v All `trans_matrix` rows have values greater than or equal to 0.
    Output
      <multigrain_graph>
      Hypothesis weights:
      [1] 0.1 0.2 0.7
      
      Transition matrix:
           [,1] [,2] [,3]
      [1,]  0.0    0  1.0
      [2,]  0.5    0  0.5
      [3,]  0.9    0  0.0

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7),
      trans_matrix = matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0, 0), nrow = 3, byrow = TRUE)),
      sum_to_one_constraint = TRUE, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` rows have values less than or equal to 1.
      v All `trans_matrix` rows have values greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 3: [0.9, 0, 0] has a sum of 0.9.
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.

# validate_multigrain_graph with error_on_fail

    Code
      validate_multigrain_graph(mg, verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` rows have values less than or equal to 1.
      v All `trans_matrix` rows have values greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 3: [0.9, 0, 0] has a sum of 0.9.
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.

---

    Code
      validate_multigrain_graph(mg, verbose = "detail", error_on_fail = FALSE)
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      v `hyp_weight` is complete and sums up to 1.
      v `trans_matrix` is a square matrix.
      v `trans_matrix` has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      v All `trans_matrix` rows have values less than or equal to 1.
      v All `trans_matrix` rows have values greater than or equal to 0.
      x One or more complete `trans_matrix` rows do not sum up to 1.
        * Row 3: [0.9, 0, 0] has a sum of 0.9.
    Output
      <multigrain_graph>
      Hypothesis weights:
      [1] 0.1 0.2 0.7
      
      Transition matrix:
           [,1] [,2] [,3]
      [1,]  0.0    0  1.0
      [2,]  0.5    0  0.5
      [3,]  0.9    0  0.0

