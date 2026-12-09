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

# validate_multigrain_graph fails

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)))
    Condition
      Error in `validate_vec_sum()`:
      ! could not find function "validate_vec_sum"

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)), verbose = "info")
    Condition
      Error in `validate_vec_sum()`:
      ! could not find function "validate_vec_sum"

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)), verbose = "detail")
    Condition
      Error in `validate_vec_sum()`:
      ! could not find function "validate_vec_sum"

# validate_multigrain_graph with error_on_fail

    Code
      validate_multigrain_graph(mg, verbose = "detail")
    Condition
      Error in `validate_vec_sum()`:
      ! could not find function "validate_vec_sum"

