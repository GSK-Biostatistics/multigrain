# validate_graph_constraint passes

    Code
      validated_gc <- validate_graph_constraint(graph_constraint(c(NA, NA, 0, 0, 0),
      matrix(c(0, 0.8, 0.2, 0, 0, NA, 0, 0, NA, 0, 0, 0.9, 0, 0.1, 0, 0.9, NA, NA, 0,
        0, 1, 0, 0, 0, 0), nrow = 5, byrow = TRUE)), verbose = "detail")
    Message
      v `hyp_constraint` is defined for optimising 2 weights.
      v All `hyp_constraint` values are greater than or equal to 0.
      v All `hyp_constraint` values are less than or equal to 1.
      v The sum of the incomplete `hyp_constraint` is less than 1.
      v `trans_constraint` is a square matrix.
      v All values on the `trans_constraint` diagonal are 0.
      v `trans_constraint` has 5 rows and 5 columns.
      v All `trans_constraint` rows have values less than or equal to 1.
      v All `trans_constraint` rows have values greater than or equal to 0.
      v All complete `trans_constraint` rows sum up to 1.
      v All incomplete `trans_constraint` rows have a sum less than 1.
      v All `trans_constraint` rows have a valid number of optimisable values.
      v There are hypothesis or transition weights to optimise.

# validate_graph_constraint fails

    Code
      validate_graph_constraint(new_graph_constraint(c(NA, NA, 0, 0), matrix(c(0, 0.8,
        0.3, 0, 0, NA, 0, -0.1, NA, 0, 0, 0.8, 0, 0.1, NA, 1.1, 0, NA, 0, NA, NA, 0,
        NA, 0, 0.1, 0, 0, 0, 0.1, 0, 0, NA, NA, 1, 0), nrow = 7, byrow = TRUE)))
    Message
      x `trans_constraint` is not a square matrix.
      x One or more values on the `trans_constraint` diagonal are not 0.
      x `trans_constraint` must have 4 rows and 4 columns. It has 7 rows and 5 columns.
      x One or more `trans_constraint` rows have values greater than 1.
        * Row 4: [1.1, 0, NA, 0, NA] has 1 value greater than 1: 1.1.
      x One or more `trans_constraint` rows have negative values.
        * Row 2: [NA, 0, -0.1, NA, 0] has 1 value less than 0: -0.1.
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 1: [0, 0.8, 0.3, 0, 0] has a sum of 1.1.
        * Row 6: [0, 0, 0, 0.1, 0] has a sum of 0.1.
      x One or more incomplete `trans_constraint` rows do not have a sum less than 1.
        * Row 4: [1.1, 0, NA, 0, NA] has a sum of 1.1.
        * Row 7: [0, NA, NA, 1, 0] has a sum of 1.
      x One or more `trans_constraint` rows have an invalid number of optimisable values.
        * Row 3: [0, 0.8, 0, 0.1, NA] contains a single `NA`.
    Condition
      Error:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

# validate_gc_not_full works

    Code
      expr_to_print
    Output
      validate_gc_not_full(new_graph_constraint(c(1, 0, 0), matrix(c(0, 
          1, 0, 0.3, 0, 0.7, 1, 0, 0))))
    Code
      result
    Message
      x There are no hypothesis or transition weights to optimise.

---

    Code
      expr_to_print
    Output
      validate_gc_not_full(new_graph_constraint(c(1, 0, 0), matrix(c(0, 
          1, 0, NA, 0, NA, 1, 0, 0))))
    Code
      result
    Message
      v There are hypothesis or transition weights to optimise.

# graph_constraint() fails when no optimisable values

    Code
      graph_constraint(c(1, 0, 0), rbind(c(0, 1, 0), c(0.3, 0, 0.7), c(1, 0, 0)))
    Message
      x There are no hypothesis or transition weights to optimise.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

# trans_constraint row sum validation with small differences

    Code
      graph_constraint(trans_constraint = test_trans_constraint, tolerance = 0)
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 2: [0.18..., 0, 0.34..., 0.25..., 0.21...] has a sum of 1.000000000004.
        * Row 3: [0.45..., 0.11..., 0, 0.39..., 0.03...] has a sum of 1.000000000004.
        * Row 4: [0.25..., 0.27..., 0.12..., 0, 0.33...] has a sum of 1.000000000004.
        * Row 5: [0.22..., 0.42..., 0.16..., 0.17..., 0] has a sum of 1.000000000004.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

