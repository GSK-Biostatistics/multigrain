# validate_multigrain_graph passes

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7),
      trans_matrix = matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.1, 0), nrow = 3, byrow = TRUE)),
      verbose = TRUE)
    Message
      v All `hyp_weight` values are less than or equal to 1 (within tolerance).
      v All `hyp_weight` values are greater than or equal to 0.
      v The sum of `hyp_weight` is 1.
      v The `trans_matrix` is square.
      v The `trans_matrix` has 3 rows and 3 columns.
      v All values on the `trans_matrix` diagonal are 0.
      v No `trans_matrix` rows contain missing values.
      v All `trans_matrix` values are less than or equal to 1 (within tolerance).
      v All `trans_matrix` values are greater than or equal to 0.
      v All `trans_matrix` rows sum up to 1.
    Output
      $hyp_weight
      [1] 0.1 0.2 0.7
      
      $trans_matrix
           [,1] [,2] [,3]
      [1,]  0.0  0.0  1.0
      [2,]  0.5  0.0  0.5
      [3,]  0.9  0.1  0.0
      
      attr(,"class")
      [1] "multigrain_graph"
      attr(,"m")
      [1] 3
      attr(,"tolerance")
      [1] 1.490116e-08
      attr(,"validation_status")
      # A tibble: 10 x 3
         check                    passed message                                      
         <chr>                    <lgl>  <chr>                                        
       1 hyp_weight_gt1           TRUE   All `hyp_weight` values are less than or equ~
       2 hyp_weight_lt0           TRUE   All `hyp_weight` values are greater than or ~
       3 hyp_weight_sum           TRUE   The sum of `hyp_weight` is {.field 1}.       
       4 trans_matrix_square      TRUE   The `trans_matrix` is square.                
       5 trans_matrix_consistency TRUE   The `trans_matrix` has {.field 3} rows and {~
       6 trans_matrix_diagonal    TRUE   All values on the `trans_matrix` diagonal ar~
       7 trans_matrix_complete    TRUE   No `trans_matrix` rows contain missing value~
       8 trans_matrix_gt1         TRUE   All `trans_matrix` values are less than or e~
       9 trans_matrix_lt0         TRUE   All `trans_matrix` values are greater than o~
      10 trans_matrix_row_sums    TRUE   All `trans_matrix` rows sum up to {.field 1}.
      attr(,"valid")
      [1] TRUE

# validate_multigrain_graph fails

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)))
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.
      x The sum of `hyp_weight` is not 1.
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      x Some `trans_matrix` values are greater than 1.
      x Some `trans_matrix` values are less than 0.
      x At least one `trans_matrix` row does not sum up to 1.

---

    Code
      validate_multigrain_graph(new_multigrain_graph(hyp_weight = c(0.1, 0.2, 0.7,
        0.1), trans_matrix = matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 0.9, -0.1, 0), nrow = 3,
      byrow = TRUE)), verbose = TRUE)
    Message
      v All `hyp_weight` values are less than or equal to 1 (within tolerance).
      v All `hyp_weight` values are greater than or equal to 0.
      x The sum of `hyp_weight` is not 1.
      v The `trans_matrix` is square.
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      v All values on the `trans_matrix` diagonal are 0.
      v No `trans_matrix` rows contain missing values.
      x Some `trans_matrix` values are greater than 1.
      x Some `trans_matrix` values are less than 0.
      x At least one `trans_matrix` row does not sum up to 1.
    Condition
      Error:
      ! The supplied `hyp_weight` and `trans_matrix` do not build a valid graph.
      x The sum of `hyp_weight` is not 1.
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.
      x Some `trans_matrix` values are greater than 1.
      x Some `trans_matrix` values are less than 0.
      x At least one `trans_matrix` row does not sum up to 1.

