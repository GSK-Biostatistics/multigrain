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
      new_multigrain_graph(hyp_weight = c(0.5, 0.5, 0), trans_matrix = matrix(c(0,
        0.2, 0.8, 0.3, 0, 0.7, 0.1, 0.9, 0), nrow = 3, byrow = TRUE),
      sum_to_one_constraint = "foo")
    Condition
      Error in `new_multigrain_graph()`:
      ! is.logical(sum_to_one_constraint) is not TRUE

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

