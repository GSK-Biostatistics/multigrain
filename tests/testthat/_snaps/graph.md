# new_multigrain_graph() complains with undesired inputs

    Code
      new_multigrain_graph(hyp_weight = "a")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(hyp_weight) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0, 0, 0), trans_matrix = "b")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(trans_matrix) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0, 0, 0), trans_matrix = c(0, 0, 0))
    Condition
      Error in `new_multigrain_graph()`:
      ! is.matrix(trans_matrix) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0.5, 0.5, 0, 0), trans_matrix = matrix(c(0,
        0.1, 0.9, 0, 0.2, 0, 0.8, 0, 0.3, 0.7, 0, 0, 0.4, 0.6, 0, 0), nrow = 4,
      byrow = TRUE), tolerance = "a")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(tolerance) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = "a")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(hyp_weight) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0, 0, 0), trans_matrix = "b")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(trans_matrix) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0, 0, 0), trans_matrix = c(0, 0, 0))
    Condition
      Error in `new_multigrain_graph()`:
      ! is.matrix(trans_matrix) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0.5, 0.5, 0, 0), trans_matrix = matrix(c(0,
        0.1, 0.9, 0, 0.2, 0, 0.8, 0, 0.3, 0.7, 0, 0, 0.4, 0.6, 0, 0), nrow = 4,
      byrow = TRUE), tolerance = "a")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(tolerance) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = "a")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(hyp_weight) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0, 0, 0), trans_matrix = "b")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(trans_matrix) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0, 0, 0), trans_matrix = c(0, 0, 0))
    Condition
      Error in `new_multigrain_graph()`:
      ! is.matrix(trans_matrix) is not TRUE

---

    Code
      new_multigrain_graph(hyp_weight = c(0.5, 0.5, 0, 0), trans_matrix = matrix(c(0,
        0.1, 0.9, 0, 0.2, 0, 0.8, 0, 0.3, 0.7, 0, 0, 0.4, 0.6, 0, 0), nrow = 4,
      byrow = TRUE), tolerance = "a")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.double(tolerance) is not TRUE

# check_multigrain_graph

    Code
      check_multigrain_graph("foo")
    Condition
      Error:
      ! `"foo"` must be a multigrain graph object, not the string "foo".

---

    Code
      check_multigrain_graph("foo")
    Condition
      Error:
      ! `"foo"` must be a multigrain graph object, not the string "foo".

---

    Code
      check_multigrain_graph("foo")
    Condition
      Error:
      ! `"foo"` must be a multigrain graph object, not the string "foo".

# graph_get_m

    Code
      graph_get_m("foo")
    Condition
      Error in `graph_get_m()`:
      ! `graph` must be a multigrain graph object, not the string "foo".

---

    Code
      graph_get_m("foo")
    Condition
      Error in `graph_get_m()`:
      ! `graph` must be a multigrain graph object, not the string "foo".

---

    Code
      graph_get_m("foo")
    Condition
      Error in `graph_get_m()`:
      ! `graph` must be a multigrain graph object, not the string "foo".

# graph_get_validation_status

    Code
      graph_get_validation_status("foo")
    Condition
      Error in `graph_get_validation_status()`:
      ! `graph` must be a multigrain graph object, not the string "foo".

---

    Code
      graph_get_validation_status("foo")
    Condition
      Error in `graph_get_validation_status()`:
      ! `graph` must be a multigrain graph object, not the string "foo".

---

    Code
      graph_get_validation_status("foo")
    Condition
      Error in `graph_get_validation_status()`:
      ! `graph` must be a multigrain graph object, not the string "foo".

# multigrain_graph print method works

    Code
      multigrain_graph(hyp_weight = c(0.1, 0.2, 0.3, 0.4), trans_matrix = matrix(c(0,
        0.1, 0.2, 0.7, 0.2, 0, 0.3, 0.5, 0.3, 0.4, 0, 0.3, 0.4, 0.5, 0.1, 0), nrow = 4,
      byrow = TRUE))
    Output
      <multigrain_graph>
      Hypothesis weights:
      [1] 0.1 0.2 0.3 0.4
      
      Transition matrix:
           [,1] [,2] [,3] [,4]
      [1,]  0.0  0.1  0.2  0.7
      [2,]  0.2  0.0  0.3  0.5
      [3,]  0.3  0.4  0.0  0.3
      [4,]  0.4  0.5  0.1  0.0

---

    Code
      multigrain_graph(hyp_weight = c(0.1, 0.2, 0.3, 0.4), trans_matrix = matrix(c(0,
        0.1, 0.2, 0.7, 0.2, 0, 0.3, 0.5, 0.3, 0.4, 0, 0.3, 0.4, 0.5, 0.1, 0), nrow = 4,
      byrow = TRUE))
    Output
      <multigrain_graph>
      Hypothesis weights:
      [1] 0.1 0.2 0.3 0.4
      
      Transition matrix:
           [,1] [,2] [,3] [,4]
      [1,]  0.0  0.1  0.2  0.7
      [2,]  0.2  0.0  0.3  0.5
      [3,]  0.3  0.4  0.0  0.3
      [4,]  0.4  0.5  0.1  0.0

---

    Code
      multigrain_graph(hyp_weight = c(0.1, 0.2, 0.3, 0.4), trans_matrix = matrix(c(0,
        0.1, 0.2, 0.7, 0.2, 0, 0.3, 0.5, 0.3, 0.4, 0, 0.3, 0.4, 0.5, 0.1, 0), nrow = 4,
      byrow = TRUE))
    Output
      <multigrain_graph>
      Hypothesis weights:
      [1] 0.1 0.2 0.3 0.4
      
      Transition matrix:
           [,1] [,2] [,3] [,4]
      [1,]  0.0  0.1  0.2  0.7
      [2,]  0.2  0.0  0.3  0.5
      [3,]  0.3  0.4  0.0  0.3
      [4,]  0.4  0.5  0.1  0.0

# validate_multigrain_graph passes

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7),
      trans_matrix = matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.1, 0), nrow = 3, byrow = TRUE)),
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
      v All complete row sums are equal to 1.
      v Row 1: complete row with a sum equal to 1.
      v Row 2: complete row with a sum equal to 1.
      v Row 3: complete row with a sum equal to 1.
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
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.
      x The sum of the complete `hyp_weight` is not equal to 1.
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      x Some `trans_matrix` values are greater than 1.
      x Some `trans_matrix` values are less than 0.
      x Some complete row sums are not equal to 1.
      x Row 1: complete row with a sum not equal to 1.
      x Row 3: complete row with a sum not equal to 1.

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)), verbose = "info")
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.
      x The sum of the complete `hyp_weight` is not equal to 1.
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      x Some `trans_matrix` values are greater than 1.
      x Some `trans_matrix` values are less than 0.
      x Some complete row sums are not equal to 1.
      x Row 1: complete row with a sum not equal to 1.
      x Row 3: complete row with a sum not equal to 1.

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)), verbose = "detail")
    Message
      v `hyp_weight` does not contain missing values.
      v All `hyp_weight` values are less than or equal to 1.
      v All `hyp_weight` values are greater than or equal to 0.
      x The sum of the complete `hyp_weight` is not equal to 1.
      v `trans_matrix` is a square matrix.
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      v No `trans_matrix` rows contain missing values.
      v All values on the `trans_matrix` diagonal are 0.
      x Some `trans_matrix` values are greater than 1.
      x Some `trans_matrix` values are less than 0.
      x Some complete row sums are not equal to 1.
      x Row 1: complete row with a sum not equal to 1.
      v Row 2: complete row with a sum equal to 1.
      x Row 3: complete row with a sum not equal to 1.
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.
      x The sum of the complete `hyp_weight` is not equal to 1.
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      x Some `trans_matrix` values are greater than 1.
      x Some `trans_matrix` values are less than 0.
      x Some complete row sums are not equal to 1.
      x Row 1: complete row with a sum not equal to 1.
      x Row 3: complete row with a sum not equal to 1.

# validate_multigrain_graph with sum_to_one_constraint

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7),
      trans_matrix = matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0, 0), nrow = 3, byrow = TRUE)),
      sum_to_one_constraint = FALSE, verbose = "detail")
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
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.
      x Some complete row sums are not equal to 1.
      x Row 3: complete row with a sum not equal to 1.

# validate_multigrain_graph with error_on_fail

    Code
      validate_multigrain_graph(mg, verbose = "detail")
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
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.
      x Some complete row sums are not equal to 1.
      x Row 3: complete row with a sum not equal to 1.

---

    Code
      validate_multigrain_graph(mg, verbose = "detail", error_on_fail = FALSE)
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
    Output
      <multigrain_graph>
      Hypothesis weights:
      [1] 0.1 0.2 0.7
      
      Transition matrix:
           [,1] [,2] [,3]
      [1,]  0.0    0  1.0
      [2,]  0.5    0  0.5
      [3,]  0.9    0  0.0

