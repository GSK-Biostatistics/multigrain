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
      x Some values on the `trans_matrix` diagonal are not 0.

# validate_matrix_diagonal() with NAs on the diagonal fails

    Code
      expr_to_print
    Output
      validate_matrix_diagonal(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, NA), 
          nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x Some values on the `trans_constraint` diagonal are not 0.

# validate_matrix_dims works

    Code
      expr_to_print
    Output
      validate_matrix_dims(mg, m = 3, arg_name = "trans_matrix")
    Code
      result
    Message
      v The `trans_matrix` has 3 rows and 3 columns.

---

    Code
      expr_to_print
    Output
      validate_matrix_dims(mg, m = 4, arg_name = "trans_matrix")
    Code
      result
    Message
      x The `trans_matrix` must have 4 rows and 4 columns. It has 3 rows and 3 columns.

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

---

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 
          0.9, 0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x Some `trans_constraint` values are greater than 1.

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

# validate_matrix_upper_bound with tolerance

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(mg)
    Code
      result
    Message
      x Some `trans_constraint` values are greater than 1.

---

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(mg, tolerance = 1e-04)
    Code
      result
    Message
      v All `trans_constraint` values are less than or equal to 1.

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

---

    Code
      expr_to_print
    Output
      validate_matrix_non_negative(matrix(c(0, -0.1, 1, 0.5, 0, 0.5, 
          0.9, 0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Message
      x Some `trans_constraint` values are less than 0.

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

# validate_matrix_row_sum works with complete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.1, 
          0), nrow = 3, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 4 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_complete_sum TRUE   All {.emph complete} row sums are equal to ~ FALSE    
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equa~ TRUE     
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equa~ TRUE     
      4 vec_complete_sum TRUE   Row 3: {.emph complete} row with a sum equa~ TRUE     

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.2, 
          0), nrow = 3, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 4 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_complete_sum FALSE  Some {.emph complete} row sums are not equa~ FALSE    
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equa~ TRUE     
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equa~ TRUE     
      4 vec_complete_sum FALSE  Row 3: {.emph complete} row with a sum not ~ TRUE     

# validate_matrix_row_sum with tolerance

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg)
    Code
      result
    Output
      # A tibble: 4 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_complete_sum FALSE  Some {.emph complete} row sums are not equa~ FALSE    
      2 vec_complete_sum FALSE  Row 1: {.emph complete} row with a sum not ~ TRUE     
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equa~ TRUE     
      4 vec_complete_sum TRUE   Row 3: {.emph complete} row with a sum equa~ TRUE     

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg, tolerance = 1e-04)
    Code
      result
    Output
      # A tibble: 4 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_complete_sum TRUE   All {.emph complete} row sums are equal to ~ FALSE    
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equa~ TRUE     
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equa~ TRUE     
      4 vec_complete_sum TRUE   Row 3: {.emph complete} row with a sum equa~ TRUE     

# validate_matrix_row_sum works with incomplete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, NA, NA, 0.3, 0.5, 0, 0.4, 
          NA, 0.9, NA, 0, NA, 0.6, NA, NA, 0), nrow = 4, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 5 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_incomplete_sum TRUE   All {.emph incomplete} row sums are less ~ FALSE    
      2 vec_incomplete_sum TRUE   Row 1: {.emph incomplete} row with a sum ~ TRUE     
      3 vec_incomplete_sum TRUE   Row 2: {.emph incomplete} row with a sum ~ TRUE     
      4 vec_incomplete_sum TRUE   Row 3: {.emph incomplete} row with a sum ~ TRUE     
      5 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum ~ TRUE     

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, NA, NA, 1, 0.5, 0, 0.4, NA, 
          0.9, NA, 0, NA, 0.6, NA, NA, 0), nrow = 4, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 5 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_incomplete_sum FALSE  Some {.emph incomplete} row sums are grea~ FALSE    
      2 vec_incomplete_sum FALSE  Row 1: {.emph incomplete} row with a sum ~ TRUE     
      3 vec_incomplete_sum TRUE   Row 2: {.emph incomplete} row with a sum ~ TRUE     
      4 vec_incomplete_sum TRUE   Row 3: {.emph incomplete} row with a sum ~ TRUE     
      5 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum ~ TRUE     

# validate_matrix_row_sum with a mix of complete & incomplete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg)
    Code
      result
    Output
      # A tibble: 6 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_complete_sum   FALSE  Some {.emph complete} row sums are not eq~ FALSE    
      2 vec_complete_sum   FALSE  Row 1: {.emph complete} row with a sum no~ TRUE     
      3 vec_complete_sum   TRUE   Row 2: {.emph complete} row with a sum eq~ TRUE     
      4 vec_incomplete_sum FALSE  Some {.emph incomplete} row sums are grea~ FALSE    
      5 vec_incomplete_sum FALSE  Row 3: {.emph incomplete} row with a sum ~ TRUE     
      6 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum ~ TRUE     

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg, tolerance = 1e-04)
    Code
      result
    Output
      # A tibble: 6 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_complete_sum   TRUE   All {.emph complete} row sums are equal t~ FALSE    
      2 vec_complete_sum   TRUE   Row 1: {.emph complete} row with a sum eq~ TRUE     
      3 vec_complete_sum   TRUE   Row 2: {.emph complete} row with a sum eq~ TRUE     
      4 vec_complete_sum   TRUE   Row 3: {.emph complete} row with a sum eq~ TRUE     
      5 vec_incomplete_sum TRUE   All {.emph incomplete} row sums are less ~ FALSE    
      6 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum ~ TRUE     

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 0.8, NA, NA, 0, 0, 0.4, 
          0.1, 0.5, 0, 0.4, 0, 0.6, 0, 0, 0, 0, 0, 1, 0, 0, NA, NA, 
          0), nrow = 5, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 7 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_incomplete_sum TRUE   All {.emph incomplete} row sums are less ~ FALSE    
      2 vec_incomplete_sum TRUE   Row 1: {.emph incomplete} row with a sum ~ TRUE     
      3 vec_incomplete_sum TRUE   Row 5: {.emph incomplete} row with a sum ~ TRUE     
      4 vec_complete_sum   TRUE   All {.emph complete} row sums are equal t~ FALSE    
      5 vec_complete_sum   TRUE   Row 2: {.emph complete} row with a sum eq~ TRUE     
      6 vec_complete_sum   TRUE   Row 3: {.emph complete} row with a sum eq~ TRUE     
      7 vec_complete_sum   TRUE   Row 4: {.emph complete} row with a sum eq~ TRUE     

