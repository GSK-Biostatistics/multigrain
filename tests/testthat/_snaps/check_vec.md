# check_vec_complete works

    Code
      cli::format_inline(result$message)
    Output
      [1] "`hyp_constraint` does not contain missing values."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "`hyp_constraint` contains missing values."

# check_vec_upper_bound works

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `hyp_constraint` values are less than or equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some `hyp_constraint` values are greater than 1."

# check_vec_upper_bound with NAs

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `hyp_constraint` values are less than or equal to 1."

# check_vec_upper_bound with tolerance

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some `hyp_constraint` values are greater than 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `hyp_constraint` values are less than or equal to 1."

# check_vec_non_negative works

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `hyp_weight` values are greater than or equal to 0."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Some `hyp_constraint` values are less than 0."

# check_vec_non_negative with NAs

    Code
      cli::format_inline(result$message)
    Output
      [1] "All `hyp_weight` values are greater than or equal to 0."

# check_vec_complete_sum works

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is not equal to 1."

# check_vec_complete_sum with tolerance

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is not equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is equal to 1."

# check_vec_complete_sum with a matrix row

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: complete row with a sum equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: complete row with a sum not equal to 1."

# check_vec_incomplete_sum works

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the incomplete `hyp_constraint` is less than 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the incomplete `hyp_constraint` is greater than or equal to 1."

# check_vec_incomplete_sum with a matrix row

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: incomplete row with a sum less than 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: incomplete row with a sum greater than or equal to 1."

# vec_sum dispatches to the correct function

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is not equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is not equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the complete `hyp_constraint` is equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the incomplete `hyp_constraint` is less than 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "The sum of the incomplete `hyp_constraint` is greater than or equal to 1."

# vec_sum with matrix row

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: complete row with a sum equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: complete row with a sum not equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: complete row with a sum not equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: complete row with a sum equal to 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: incomplete row with a sum less than 1."

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "Row 1: incomplete row with a sum greater than or equal to 1."

