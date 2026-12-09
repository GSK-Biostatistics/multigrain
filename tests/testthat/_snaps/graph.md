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

