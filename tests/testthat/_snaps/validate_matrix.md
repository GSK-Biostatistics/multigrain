# validate_matrix_square() works

    Code
      expr_to_print
    Output
      validate_matrix_square(matrix(0, nrow = 3, ncol = 3))
    Code
      result
    Output
      # A tibble: 1 x 3
        check         passed message                                    
        <chr>         <lgl>  <chr>                                      
      1 matrix_square TRUE   {.arg trans_constraint} is a square matrix.

---

    Code
      expr_to_print
    Output
      validate_matrix_square(matrix(0, nrow = 3, ncol = 2))
    Code
      result
    Output
      # A tibble: 1 x 3
        check         passed message                                        
        <chr>         <lgl>  <chr>                                          
      1 matrix_square FALSE  {.arg trans_constraint} is not a square matrix.

# validate_matrix_square() handles a single row or column

    Code
      expr_to_print
    Output
      validate_matrix_square(matrix(0, nrow = 1, ncol = 1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check         passed message                                    
        <chr>         <lgl>  <chr>                                      
      1 matrix_square TRUE   {.arg trans_constraint} is a square matrix.

# validate_matrix_diagonal() works 

    Code
      expr_to_print
    Output
      validate_matrix_diagonal(matrix(0, nrow = 3, ncol = 3))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_diagonal TRUE   All values on the {.arg trans_constraint} diagonal are~

---

    Code
      expr_to_print
    Output
      validate_matrix_diagonal(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0, 0.1), nrow = 3, byrow = TRUE), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_diagonal FALSE  Some values on the {.arg trans_matrix} diagonal are no~

# validate_matrix_diagonal() with NAs on the diagonal fails

    Code
      expr_to_print
    Output
      validate_matrix_diagonal(matrix(c(0, 0, 0, 0, 0, 0, 0, 0, NA), 
          nrow = 3, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_diagonal FALSE  Some values on the {.arg trans_constraint} diagonal ar~

# validate_matrix_dims works

    Code
      expr_to_print
    Output
      validate_matrix_dims(mg, m = 3, arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check       passed message                                                    
        <chr>       <lgl>  <chr>                                                      
      1 matrix_dims TRUE   The {.arg trans_matrix} has {.field 3} rows and {.field 3}~

---

    Code
      expr_to_print
    Output
      validate_matrix_dims(mg, m = 4, arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check       passed message                                                    
        <chr>       <lgl>  <chr>                                                      
      1 matrix_dims FALSE  The {.arg trans_matrix} must have {.field 4} rows and {.fi~

# validate_matrix_complete works

    Code
      expr_to_print
    Output
      validate_matrix_complete(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_complete TRUE   No {.arg trans_constraint} rows contain missing values.

---

    Code
      expr_to_print
    Output
      validate_matrix_complete(matrix(c(0, NA, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_complete FALSE  One or more {.arg trans_constraint} rows contain missi~

# validate_matrix_upper_bound works

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE), arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound TRUE   All {.arg trans_constraint} values are less than or~

---

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(matrix(c(0, 0, 1.1, 0.5, 0, 0.5, 
          0.9, 0.1, 0), nrow = 3, byrow = TRUE), arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound FALSE  Some {.arg trans_constraint} values are greater tha~

# validate_matrix_upper_bound passes with NAs

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(matrix(c(0, 0, 1, 0.5, 0, NA, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE), arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound TRUE   All {.arg trans_constraint} values are less than or~

# validate_matrix_upper_bound with tolerance

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(mg, arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound FALSE  Some {.arg trans_constraint} values are greater tha~

---

    Code
      expr_to_print
    Output
      validate_matrix_upper_bound(mg, tolerance = 1e-04, arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound TRUE   All {.arg trans_constraint} values are less than or~

# validate_matrix_non_negative works

    Code
      expr_to_print
    Output
      validate_matrix_non_negative(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE), arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check               passed message                                            
        <chr>               <lgl>  <chr>                                              
      1 matrix_non_negative TRUE   All {.arg trans_constraint} values are greater tha~

---

    Code
      expr_to_print
    Output
      validate_matrix_non_negative(matrix(c(0, -0.1, 1, 0.5, 0, 0.5, 
          0.9, 0.1, 0), nrow = 3, byrow = TRUE), arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check               passed message                                            
        <chr>               <lgl>  <chr>                                              
      1 matrix_non_negative FALSE  Some {.arg trans_constraint} values are less than ~

# validate_matrix_non_negative passes with NAs

    Code
      expr_to_print
    Output
      validate_matrix_non_negative(matrix(c(0, 0, 1, 0.5, 0, NA, 0.9, 
          0.1, 0), nrow = 3, byrow = TRUE), arg_name = "trans_constraint")
    Code
      result
    Output
      # A tibble: 1 x 3
        check               passed message                                            
        <chr>               <lgl>  <chr>                                              
      1 matrix_non_negative TRUE   All {.arg trans_constraint} values are greater tha~

# validate_matrix_row_sum works with complete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.1, 
          0), nrow = 3, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 4 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   All complete rows sums are equal to 1                 
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equal to {.fie~
      4 vec_complete_sum TRUE   Row 3: {.emph complete} row with a sum equal to {.fie~

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, 0, 1, 0.5, 0, 0.5, 0.9, 0.2, 
          0), nrow = 3, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 4 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  Some complete rows sums are not equal to 1            
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equal to {.fie~
      4 vec_complete_sum FALSE  Row 3: {.emph complete} row with a sum not equal to {~

# validate_matrix_row_sum with tolerance

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg)
    Code
      result
    Output
      # A tibble: 4 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  Some complete rows sums are not equal to 1            
      2 vec_complete_sum FALSE  Row 1: {.emph complete} row with a sum not equal to {~
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equal to {.fie~
      4 vec_complete_sum TRUE   Row 3: {.emph complete} row with a sum equal to {.fie~

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg, tolerance = 1e-04)
    Code
      result
    Output
      # A tibble: 4 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   All complete rows sums are equal to 1                 
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equal to {.fie~
      4 vec_complete_sum TRUE   Row 3: {.emph complete} row with a sum equal to {.fie~

# validate_matrix_row_sum works with incomplete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, NA, NA, 0.3, 0.5, 0, 0.4, 
          NA, 0.9, NA, 0, NA, 0.6, NA, NA, 0), nrow = 4, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 5 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum TRUE   All incomplete rows sums are less than 1            
      2 vec_incomplete_sum TRUE   Row 1: {.emph incomplete} row with a sum less than ~
      3 vec_incomplete_sum TRUE   Row 2: {.emph incomplete} row with a sum less than ~
      4 vec_incomplete_sum TRUE   Row 3: {.emph incomplete} row with a sum less than ~
      5 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum less than ~

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(matrix(c(0, NA, NA, 1, 0.5, 0, 0.4, NA, 
          0.9, NA, 0, NA, 0.6, NA, NA, 0), nrow = 4, byrow = TRUE))
    Code
      result
    Output
      # A tibble: 5 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum FALSE  Some incomplete rows sums as greater than or equal ~
      2 vec_incomplete_sum FALSE  Row 1: {.emph incomplete} row with a sum greater th~
      3 vec_incomplete_sum TRUE   Row 2: {.emph incomplete} row with a sum less than ~
      4 vec_incomplete_sum TRUE   Row 3: {.emph incomplete} row with a sum less than ~
      5 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum less than ~

# validate_matrix_row_sum with a mix of complete and incomplete rows

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg)
    Code
      result
    Output
      # A tibble: 6 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_complete_sum   FALSE  Some complete rows sums are not equal to 1          
      2 vec_complete_sum   FALSE  Row 1: {.emph complete} row with a sum not equal to~
      3 vec_complete_sum   TRUE   Row 2: {.emph complete} row with a sum equal to {.f~
      4 vec_incomplete_sum FALSE  Some incomplete rows sums as greater than or equal ~
      5 vec_incomplete_sum FALSE  Row 3: {.emph incomplete} row with a sum greater th~
      6 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum less than ~

---

    Code
      expr_to_print
    Output
      validate_matrix_row_sum(mg, tolerance = 1e-04)
    Code
      result
    Output
      # A tibble: 6 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_complete_sum   TRUE   All complete rows sums are equal to 1               
      2 vec_complete_sum   TRUE   Row 1: {.emph complete} row with a sum equal to {.f~
      3 vec_complete_sum   TRUE   Row 2: {.emph complete} row with a sum equal to {.f~
      4 vec_complete_sum   TRUE   Row 3: {.emph complete} row with a sum equal to {.f~
      5 vec_incomplete_sum TRUE   All incomplete rows sums are less than 1            
      6 vec_incomplete_sum TRUE   Row 4: {.emph incomplete} row with a sum less than ~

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
      # A tibble: 7 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum TRUE   All incomplete rows sums are less than 1            
      2 vec_incomplete_sum TRUE   Row 1: {.emph incomplete} row with a sum less than ~
      3 vec_incomplete_sum TRUE   Row 5: {.emph incomplete} row with a sum less than ~
      4 vec_complete_sum   TRUE   All complete rows sums are equal to 1               
      5 vec_complete_sum   TRUE   Row 2: {.emph complete} row with a sum equal to {.f~
      6 vec_complete_sum   TRUE   Row 3: {.emph complete} row with a sum equal to {.f~
      7 vec_complete_sum   TRUE   Row 4: {.emph complete} row with a sum equal to {.f~

