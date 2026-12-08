# check_matrix_square() works

    Code
      cli::format_inline(result$message)
    Output
      [1] "`trans_constraint` is a square matrix."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "`trans_constraint` is not a square matrix."

# check_matrix_square() handles a single row or column

    Code
      cli::format_inline(result$message)
    Output
      [1] "`trans_constraint` is a square matrix."

# check_matrix_diagonal() works 

    Code
      cli::format_inline(result$message)
    Output
      [1] "All values on the `trans_constraint` diagonal are 0."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some values on the `trans_matrix` diagonal are not 0."

# check_matrix_diagonal() with NAs on the diagonal fails

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some values on the `trans_constraint` diagonal are not 0."

# check_matrix_dims works

    Code
      cli::format_inline(result$message)
    Output
      [1] "The `trans_matrix` has 3 rows and 3 columns."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns."

# check_matrix_complete works

    Code
      cli::format_inline(result$message)
    Output
      [1] "No `trans_constraint` rows contain missing values."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "One or more `trans_constraint` rows contain missing values."

# check_matrix_upper_bound works

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `trans_constraint` values are less than or equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some `trans_constraint` values are greater than 1."

# check_matrix_upper_bound passes with NAs

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `trans_constraint` values are less than or equal to 1."

# check_matrix_upper_bound with tolerance

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some `trans_constraint` values are greater than 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `trans_constraint` values are less than or equal to 1."

# check_matrix_non_negative works

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `trans_constraint` values are greater than or equal to 0."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some `trans_constraint` values are less than 0."

# check_matrix_non_negative passes with NAs

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `trans_constraint` values are greater than or equal to 0."

# check_matrix_complete_row_sum works

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `trans_constraint` rows sum up to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "At least one `trans_constraint` row does not sum up to 1."

# check_matrix_complete_row_sum with tolerance

    Code
      cli::format_inline(result$message)
    Output
      [1] "At least one `trans_constraint` row does not sum up to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `trans_constraint` rows sum up to 1."

