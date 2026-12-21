# validate_vec_complete works

    Code
      expr_to_print
    Output
      validate_vec_complete(c(0, 0, 0))
    Code
      result
    Message
      v `hyp_constraint` does not contain missing values.

---

    Code
      expr_to_print
    Output
      validate_vec_complete(c(0, 0, 0, NA))
    Code
      result
    Message
      x `hyp_constraint` contains missing values.

# validate_vec_upper_bound works

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 0))
    Code
      result
    Message
      v All `hyp_constraint` values are less than or equal to 1.

---

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 1.1))
    Code
      result
    Message
      x One or more `hyp_constraint` values are greater than 1.

# validate_vec_upper_bound with NAs

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 0, NA))
    Code
      result
    Message
      v All `hyp_constraint` values are less than or equal to 1.

# validate_vec_upper_bound with tolerance

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 1.0001))
    Code
      result
    Message
      x One or more `hyp_constraint` values are greater than 1.

---

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 1.0001), tolerance = 0.001)
    Code
      result
    Message
      v All `hyp_constraint` values are less than or equal to 1.

# validate_vec_upper_bound with a matrix row

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result

---

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0.2, 0.3, 0.4, 1.0001), arg_name = "trans_matrix")
    Code
      result
    Message
        * Row 1: [0, 0.2, 0.3, 0.4, 1.0001] has 1 value greater than 1: 1.0001.

# validate_vec_non_negative works

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0, 0), arg_name = "hyp_weight")
    Code
      result
    Message
      v All `hyp_weight` values are greater than or equal to 0.

---

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0, -0.1))
    Code
      result
    Message
      x One or more `hyp_constraint` values are less than 0.

# validate_vec_non_negative with NAs

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0, 0, NA), arg_name = "hyp_weight")
    Code
      result
    Message
      v All `hyp_weight` values are greater than or equal to 0.

# validate_vec_non_negative with a matrix row

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result

---

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0, -0.1, -0.5), arg_name = "trans_matrix")
    Code
      result
    Message
        * Row 1: [0, 0, -0.1, -0.5] has 2 values less than 0: -0.1 and -0.5.

# validate_vec_complete_sum works

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Message
      v `hyp_constraint` is complete and sums up to 1.

---

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0))
    Code
      result
    Message
      x `hyp_constraint` is complete and does not sum up to 1.

# validate_vec_complete_sum with tolerance

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Message
      x `hyp_constraint` is complete and does not sum up to 1.

---

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), tolerance = 1e-04)
    Code
      result
    Message
      v `hyp_constraint` is complete and sums up to 1.

# validate_vec_complete_sum with a matrix row

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result

---

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0), arg_name = "trans_matrix")
    Code
      result
    Message
        * Row 1: [0, 0.2, 0.3, 0.4, 0] has a sum of 0.9.

# validate_vec_incomplete_sum works

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA))
    Code
      result
    Message
      v The sum of the incomplete `hyp_constraint` is less than 1.

---

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1))
    Code
      result
    Message
      x The sum of the incomplete `hyp_constraint` is greater than or equal to 1.

# validate_vec_incomplete_sum with a matrix row

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA), arg_name = "trans_matrix")
    Code
      result

---

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1), arg_name = "trans_matrix")
    Code
      result
    Message
        * Row 1: [0, 0.2, 0.3, 0.4, NA, 0.1] has a sum of 1.

# validate_vec_sum dispatches to the correct function

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Message
      v `hyp_constraint` is complete and sums up to 1.

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0))
    Code
      result
    Message
      x `hyp_constraint` is complete and does not sum up to 1.

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Message
      x `hyp_constraint` is complete and does not sum up to 1.

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), tolerance = 1e-04)
    Code
      result
    Message
      v `hyp_constraint` is complete and sums up to 1.

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA))
    Code
      result
    Message
      v The sum of the incomplete `hyp_constraint` is less than 1.

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1))
    Code
      result
    Message
      x The sum of the incomplete `hyp_constraint` is greater than or equal to 1.

# validate_vec_sum with matrix row

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0), arg_name = "trans_matrix")
    Code
      result
    Message
        * Row 1: [0, 0.2, 0.3, 0.4, 0] has a sum of 0.9.

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result
    Message
        * Row 1: [0.0001, 0.2, 0.3, 0.4, 0.1] has a sum of 1.0001.

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), tolerance = 1e-04, 
          arg_name = "trans_matrix")
    Code
      result

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA), arg_name = "trans_matrix")
    Code
      result

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1), arg_name = "trans_matrix")
    Code
      result
    Message
        * Row 1: [0, 0.2, 0.3, 0.4, NA, 0.1] has a sum of 1.

# validate_vec_na_num works

    Code
      expr_to_print
    Output
      validate_vec_na_num(c(0, 0, 0))
    Code
      result
    Message
      v `hyp_constraint` is defined for optimising 0 weights.

---

    Code
      expr_to_print
    Output
      validate_vec_na_num(c(0, 0, 0, NA, NA))
    Code
      result
    Message
      v `hyp_constraint` is defined for optimising 2 weights.

---

    Code
      expr_to_print
    Output
      validate_vec_na_num(c(0, 0, 0, NA))
    Code
      result
    Message
      x `hyp_constraint` cannot have a single optimisable (i.e. `NA`) value.

# validate_vec_na_num works with a matrix row

    Code
      expr_to_print
    Output
      validate_vec_na_num(c(0, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_constraint")
    Code
      result
    Message
      v Row 1: [0, 0.2, 0.3, 0.4, 0.1] has no optimisable values.

---

    Code
      expr_to_print
    Output
      validate_vec_na_num(c(0, 0.2, 0.3, 0.4, 0.1, NA, NA), arg_name = "trans_constraint")
    Code
      result
    Message
      v Row 1: [0, 0.2, 0.3, 0.4, 0.1, NA, NA] has 2 optimisable values.

---

    Code
      expr_to_print
    Output
      validate_vec_na_num(c(0, 0.2, 0.3, 0.4, 0.1, NA), arg_name = "trans_constraint")
    Code
      result
    Message
      x Row 1: [0, 0.2, 0.3, 0.4, 0.1, NA] has a single optimisable value.

