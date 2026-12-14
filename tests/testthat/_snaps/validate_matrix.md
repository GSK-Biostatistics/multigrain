# validate_matrix_square() works

    Code
      expr_to_print
    Output
      validate_matrix_square(matrix(0, nrow = 3, ncol = 3))
    Code
      result
    Message
      v `trans_constraint` is a square matrix.

---

    Code
      expr_to_print
    Output
      validate_matrix_square(matrix(0, nrow = 3, ncol = 2))
    Code
      result
    Message
      x `trans_constraint` is not a square matrix.

# validate_matrix_square() handles a single row or column

    Code
      expr_to_print
    Output
      validate_matrix_square(matrix(0, nrow = 1, ncol = 1))
    Code
      result
    Message
      v `trans_constraint` is a square matrix.

# validate_matrix_diagonal() works 

    Code
      expr_to_print
    Output
      validate_matrix_diagonal(matrix(0, nrow = 3, ncol = 3))
    Code
      result
    Message
      v All values on the `trans_constraint` diagonal are 0.

---

    Code
      expr_to_print
    Output
      validate_matrix_diagonal(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0, 0.1), nrow = 3, byrow = TRUE), arg_name = "trans_matrix")
    Code
      result
    Message
      x One or more values on the `trans_matrix` diagonal are not 0.

# validate_matrix_diagonal() with NAs on the diagonal fails

    Code
      expr_to_print
    Output
      validate_matrix_diagonal(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, NA), 
          nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x One or more values on the `trans_constraint` diagonal are not 0.

# validate_matrix_dims works

    Code
      expr_to_print
    Output
      validate_matrix_dims(mg, m = 3, arg_name = "trans_matrix")
    Code
      result
    Message
      v `trans_matrix` has 3 rows and 3 columns.

---

    Code
      expr_to_print
    Output
      validate_matrix_dims(mg, m = 4, arg_name = "trans_matrix")
    Code
      result
    Message
      x `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.

# validate_matrix_complete works

    Code
      expr_to_print
    Output
      validate_matrix_complete(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      v No `trans_constraint` rows contain missing values.

---

    Code
      expr_to_print
    Output
      validate_matrix_complete(matrix(c(0, NA, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x One or more `trans_constraint` rows contain missing values.

# validate_matrix_upper_bound works

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      v All `trans_constraint` values are less than or equal to 1.
        * Row 1: [0, 0, 1] all values are less than or equal to 1.
        * Row 2: [0.5, 0, 0.5] all values are less than or equal to 1.
        * Row 3: [0.9, 0.1, 0] all values are less than or equal to 1.

---

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 
          0.9, 0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x One or more `trans_constraint` values are greater than 1.
        * Row 1: [0, 0, 1.1] has 1 value greater than 1: 1.1.
        * Row 2: [0.5, 0, 0.5] all values are less than or equal to 1.
        * Row 3: [0.9, 0.1, 0] all values are less than or equal to 1.

# validate_matrix_upper_bound passes with NAs

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(matrix(c(0, 0, 1, 0.5, 0, NA, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      v All `trans_constraint` values are less than or equal to 1.
        * Row 1: [0, 0, 1] all values are less than or equal to 1.
        * Row 2: [0.5, 0, NA] all values are less than or equal to 1.
        * Row 3: [0.9, 0.1, 0] all values are less than or equal to 1.

# validate_matrix_upper_bound with tolerance

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(mg)
    Code
      result
    Message
      x One or more `trans_constraint` values are greater than 1.
        * Row 1: [0, 0, 1.0001] has 1 value greater than 1: 1.0001.
        * Row 2: [0.5, 0, 0.5] all values are less than or equal to 1.
        * Row 3: [0.9, 0.1, 0] all values are less than or equal to 1.

---

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(mg, tolerance = 1e-04)
    Code
      result
    Message
      v All `trans_constraint` values are less than or equal to 1.
        * Row 1: [0, 0, 1.0001] all values are less than or equal to 1.
        * Row 2: [0.5, 0, 0.5] all values are less than or equal to 1.
        * Row 3: [0.9, 0.1, 0] all values are less than or equal to 1.

# validate_matrix_non_negative works

    Code
      expr_to_print
    Output
      validate_matrix_non_negative(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      v All `trans_constraint` values are greater than or equal to 0.
        * Row 1: [0, 0, 1] all values are greater than or equal to 0.
        * Row 2: [0.5, 0, 0.5] all values are greater than or equal to 0.
        * Row 3: [0.9, 0.1, 0] all values are greater than or equal to 0.

---

    Code
      expr_to_print
    Output
      validate_matrix_non_negative(matrix(c(0, -0.1, 1, 0.5, 0, 0.5, 
          0.9, 0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x One or more `trans_constraint` values are less than 0.
        * Row 1: [0, -0.1, 1] has 1 value less than 0: -0.1.
        * Row 2: [0.5, 0, 0.5] all values are greater than or equal to 0.
        * Row 3: [0.9, 0.1, 0] all values are greater than or equal to 0.

# validate_matrix_non_negative passes with NAs

    Code
      expr_to_print
    Output
      validate_matrix_non_negative(matrix(c(0, 0, 1, 0.5, 0, NA, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      v All `trans_constraint` values are greater than or equal to 0.
        * Row 1: [0, 0, 1] all values are greater than or equal to 0.
        * Row 2: [0.5, 0, NA] all values are greater than or equal to 0.
        * Row 3: [0.9, 0.1, 0] all values are greater than or equal to 0.

# validate_matrix_row_sum works with complete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.1, 
          0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      v All complete `trans_constraint` rows sum up to 1.
        * Row 1: [0, 0, 1] has a sum of 1.
        * Row 2: [0.5, 0, 0.5] has a sum of 1.
        * Row 3: [0.9, 0.1, 0] has a sum of 1.

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.2, 
          0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 1: [0, 0, 1] has a sum of 1.
        * Row 2: [0.5, 0, 0.5] has a sum of 1.
        * Row 3: [0.9, 0.2, 0] has a sum of 1.1.

# validate_matrix_row_sum with tolerance

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg)
    Code
      result
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 1: [0, 0.0001, 1] has a sum of 1.0001.
        * Row 2: [0.5, 0, 0.5] has a sum of 1.
        * Row 3: [0.9, 0.1, 0] has a sum of 1.

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg, tolerance = 1e-04)
    Code
      result
    Message
      v All complete `trans_constraint` rows sum up to 1.
        * Row 1: [0, 0.0001, 1] has a sum of 1.
        * Row 2: [0.5, 0, 0.5] has a sum of 1.
        * Row 3: [0.9, 0.1, 0] has a sum of 1.

# validate_matrix_row_sum works with incomplete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, NA, NA, 0.3, 0.5, 0, 0.4, 
          NA, 0.9, NA, 0, NA, 0.6, NA, NA, 0), nrow = 4, byrow = TRUE))
    Code
      result
    Message
      v All incomplete `trans_constraint` rows have a sum less than 1.
        * Row 1: [0, NA, NA, 0.3] has a sum of 0.3.
        * Row 2: [0.5, 0, 0.4, NA] has a sum of 0.9.
        * Row 3: [0.9, NA, 0, NA] has a sum of 0.9.
        * Row 4: [0.6, NA, NA, 0] has a sum of 0.6.

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, NA, NA, 1, 0.5, 0, 0.4, NA, 
          0.9, NA, 0, NA, 0.6, NA, NA, 0), nrow = 4, byrow = TRUE))
    Code
      result
    Message
      x One or more incomplete `trans_constraint` rows do not have a sum less than 1.
        * Row 1: [0, NA, NA, 1] has a sum of 1.
        * Row 2: [0.5, 0, 0.4, NA] has a sum of 0.9.
        * Row 3: [0.9, NA, 0, NA] has a sum of 0.9.
        * Row 4: [0.6, NA, NA, 0] has a sum of 0.6.

# validate_matrix_row_sum with a mix of complete & incomplete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg)
    Code
      result
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 1: [0, 0.0001, 1, 0] has a sum of 1.0001.
        * Row 2: [0.5, 0, 0.5, 0] has a sum of 1.
      x One or more incomplete `trans_constraint` rows do not have a sum less than 1.
        * Row 3: [0.9, 0.1, 0, NA] has a sum of 1.
        * Row 4: [NA, NA, 0.5, 0] has a sum of 0.5.

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg, tolerance = 1e-04)
    Code
      result
    Message
      v All complete `trans_constraint` rows sum up to 1.
        * Row 1: [0, 0.0001, 1, 0] has a sum of 1.
        * Row 2: [0.5, 0, 0.5, 0] has a sum of 1.
        * Row 3: [0.9, 0.1, 0, 0] has a sum of 1.
      v All incomplete `trans_constraint` rows have a sum less than 1.
        * Row 4: [NA, NA, 0.5, 0] has a sum of 0.5.

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 0.8, NA, NA, 0, 0, 0.4, 
          0.1, 0.5, 0, 0.4, 0, 0.6, 0, 0, 0, 0, 0, 1, 0, 0, NA, NA, 
          0), nrow = 5, byrow = TRUE))
    Code
      result
    Message
      v All incomplete `trans_constraint` rows have a sum less than 1.
        * Row 1: [0, 0, 0.8, NA, NA] has a sum of 0.8.
        * Row 5: [0, 0, NA, NA, 0] has a sum of 0.
      v All complete `trans_constraint` rows sum up to 1.
        * Row 2: [0, 0, 0.4, 0.1, 0.5] has a sum of 1.
        * Row 3: [0, 0.4, 0, 0.6, 0] has a sum of 1.
        * Row 4: [0, 0, 0, 0, 1] has a sum of 1.

