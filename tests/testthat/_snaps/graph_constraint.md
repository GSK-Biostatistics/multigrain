# new_graph_constraint() complains with undesired inputs

    Code
      new_graph_constraint(hyp_constraint = "a")
    Condition
      Error in `new_graph_constraint()`:
      ! is.double(hyp_constraint) is not TRUE

---

    Code
      new_graph_constraint(hyp_constraint = c(NA, NA, 0, 0, 0), trans_constraint = "b")
    Condition
      Error in `new_graph_constraint()`:
      ! is.double(trans_constraint) is not TRUE

---

    Code
      new_graph_constraint(hyp_constraint = c(NA, NA, 0, 0, 0), trans_constraint = c(
        NA, NA, 0, 0, 0))
    Condition
      Error in `new_graph_constraint()`:
      ! is.matrix(trans_constraint) is not TRUE

---

    Code
      new_graph_constraint(hyp_constraint = c(NA, NA, 0, 0, 0), trans_constraint = matrix(
        c(NA, NA, 0, 0), nrow = 2, byrow = TRUE), names = c(NA, NA, 0, 0, 0))
    Condition
      Error in `new_graph_constraint()`:
      ! is.character(names) is not TRUE

---

    Code
      new_graph_constraint(hyp_constraint = c(NA, NA, 0, 0), trans_constraint = matrix(
        c(0, NA, NA, 0, NA, 0, NA, 0, NA, NA, 0, 0, NA, NA, 0, 0), nrow = 4, byrow = TRUE),
      tolerance = "a")
    Condition
      Error in `new_graph_constraint()`:
      ! is.double(tolerance) is not TRUE

# graph_constraint() when both hyp and trans constraints are NULL

    Code
      graph_constraint()
    Condition
      Error in `graph_constraint()`:
      ! `hyp_constraint` and `trans_constraint` cannot both be `NULL` at the same time. At least one must be supplied.

# graph_constraint complains when anything is passed via `...`

    Code
      graph_constraint(hyp_constraint = c(NA, NA, 0, 0), trans_constraint = matrix(c(
        0, NA, NA, 0, NA, 0, NA, 0, NA, NA, 0, 0, NA, NA, 0, 0), nrow = 4, byrow = TRUE),
      c("a", "b", "c", "d"))
    Condition
      Error in `graph_constraint()`:
      ! `...` must be empty.
      x Problematic argument:
      * ..1 = c("a", "b", "c", "d")
      i Did you forget to name an argument?

# graph_constraint() warns when `diagnose` is supplied

    Code
      graph_constraint(c(NA, 0.4, NA), diagnose = TRUE)
    Condition
      Warning:
      The `diagnose` argument of `graph_constraint()` is deprecated as of multigrain 1.1.0.
      i Use `graph_constraint(verbose = "detail")` instead
    Output
      <multigrain_graph_constraint>
      Constraints on hypothesis weights:
       H1  H2  H3 
       NA 0.4  NA 
      
      Constraints on transition matrix:
         H1 H2 H3
      H1  0 NA NA
      H2 NA  0 NA
      H3 NA NA  0

# graph_constraint() accepts `verbose` and forwards it to validation

    Code
      graph_constraint(hyp_constraint = c(0.5, 0.5, 1.5), verbose = "detail")
    Message
      v `hyp_constraint` is defined for optimising 0 weights.
      v All `hyp_constraint` values are greater than or equal to 0.
      x One or more `hyp_constraint` values are greater than 1.
      x `hyp_constraint` is complete and does not sum up to 1.
      v `trans_constraint` is a square matrix.
      v All values on the `trans_constraint` diagonal are 0.
      v `trans_constraint` has 3 rows and 3 columns.
      v All `trans_constraint` rows have values less than or equal to 1.
      v All `trans_constraint` rows have values greater than or equal to 0.
      v All incomplete `trans_constraint` rows have a sum less than 1.
      v All `trans_constraint` rows have a valid number of optimisable values.
      v There are hypothesis or transition weights to optimise.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

# graph_constraint: users can update hyp_constraint with validation

    Code
      gc$hyp_constraint <- "A"
    Condition
      Error in `graph_constraint()`:
      ! `hyp_constraint` must be a numeric or `NA`, not the string "A".

---

    Code
      gc[["hyp_constraint"]] <- c(1, NA, 0, 0)
    Message
      x `hyp_constraint` cannot have a single optimisable (i.e. `NA`) value.
      x The sum of the incomplete `hyp_constraint` is greater than or equal to 1.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

---

    Code
      gc["hyp_constraint", tolerance = 0] <- c(1 + 1e-11, 0, 0, 0)
    Message
      x One or more `hyp_constraint` values are greater than 1.
      x `hyp_constraint` is complete and does not sum up to 1.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

# graph_constraint: users can update trans_constraint

    Code
      gc$trans_constraint <- "A"
    Condition
      Error in `graph_constraint()`:
      ! `trans_constraint` must be a numeric matrix, not the string "A".

---

    Code
      gc[["trans_constraint"]] <- new_tc

---

    Code
      gc[["trans_constraint", tolerance = 0]] <- tolerance_tc
    Message
      x One or more `trans_constraint` rows have values greater than 1.
        * Row 1: [0, 0, 0, 1.00...] has 1 value greater than 1: 1.000000000001.
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 1: [0, 0, 0, 1.00...] has a sum of 1.000000000001.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

---

    Code
      gc[["trans_constraint", tolerance = 1e-11]] <- tolerance_tc

# graph_constraint print and summary methods

    Code
      print(gc)
    Output
      <multigrain_graph_constraint>
      Constraints on hypothesis weights:
      H1 H2 H3 H4 
      NA NA  0  0 
      
      Constraints on transition matrix:
         H1 H2 H3 H4
      H1  0 NA NA  0
      H2 NA  0 NA  0
      H3 NA NA  0  0
      H4 NA NA  0  0

---

    Code
      summary(gc)
    Output
      
      Graph constraints:
      Constraints on hypothesis weights:
      H1 H2 H3 H4 
      NA NA  0  0 
      
      Constraints on transition matrix:
         H1 H2 H3 H4
      H1  0 NA NA  0
      H2 NA  0 NA  0
      H3 NA NA  0  0
      H4 NA NA  0  0

# set methods inherit the original tolerance if unspecified

    Code
      gc[["hyp_constraint", tolerance = 1e-05]] <- c(1 + 0.001, 0, 0, 0)
    Message
      x One or more `hyp_constraint` values are greater than 1.
      x `hyp_constraint` is complete and does not sum up to 1.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

---

    Code
      gc[["hyp_constraint", tolerance = 0]] <- c(1, 0, 0, 0)
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 2: [0.7, 0, 0.30..., 0] has a sum of 1.0000000000001.
    Condition
      Error in `graph_constraint()`:
      ! The supplied `hyp_constraint` and `trans_constraint` do not build a valid graph constraint.

