# check_matrix_square() works

    Code
      result
    Output
      # A tibble: 1 x 3
        check         passed message                                    
        <chr>         <lgl>  <chr>                                      
      1 matrix_square TRUE   {.arg trans_constraint} is a square matrix.

---

    Code
      result
    Output
      # A tibble: 1 x 3
        check         passed message                                        
        <chr>         <lgl>  <chr>                                          
      1 matrix_square FALSE  {.arg trans_constraint} is not a square matrix.

# check_matrix_square() handles a single row or column

    Code
      result
    Output
      # A tibble: 1 x 3
        check         passed message                                    
        <chr>         <lgl>  <chr>                                      
      1 matrix_square TRUE   {.arg trans_constraint} is a square matrix.

# check_matrix_diagonal() works 

    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_diagonal TRUE   All values on the {.arg trans_constraint} diagonal are~

---

    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_diagonal FALSE  Some values on the {.arg trans_matrix} diagonal are no~

# check_matrix_diagonal() with NAs on the diagonal fails

    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_diagonal FALSE  Some values on the {.arg trans_constraint} diagonal ar~

# check_matrix_dims works

    Code
      result
    Output
      # A tibble: 1 x 3
        check       passed message                                                    
        <chr>       <lgl>  <chr>                                                      
      1 matrix_dims TRUE   The {.arg trans_matrix} has {.field 3} rows and {.field 3}~

---

    Code
      result
    Output
      # A tibble: 1 x 3
        check       passed message                                                    
        <chr>       <lgl>  <chr>                                                      
      1 matrix_dims FALSE  The {.arg trans_matrix} must have {.field 4} rows and {.fi~

# check_matrix_complete works

    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_complete TRUE   No {.arg trans_constraint} rows contain missing values.

---

    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 matrix_complete FALSE  One or more {.arg trans_constraint} rows contain missi~

# check_matrix_upper_bound works

    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound TRUE   All {.arg trans_constraint} values are less than or~

---

    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound FALSE  Some {.arg trans_constraint} values are greater tha~

# check_matrix_upper_bound passes with NAs

    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound TRUE   All {.arg trans_constraint} values are less than or~

# check_matrix_upper_bound with tolerance

    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound FALSE  Some {.arg trans_constraint} values are greater tha~

---

    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 matrix_upper_bound TRUE   All {.arg trans_constraint} values are less than or~

# check_matrix_non_negative works

    Code
      result
    Output
      # A tibble: 1 x 3
        check               passed message                                            
        <chr>               <lgl>  <chr>                                              
      1 matrix_non_negative TRUE   All {.arg trans_constraint} values are greater tha~

---

    Code
      result
    Output
      # A tibble: 1 x 3
        check               passed message                                            
        <chr>               <lgl>  <chr>                                              
      1 matrix_non_negative FALSE  Some {.arg trans_constraint} values are less than ~

# check_matrix_non_negative passes with NAs

    Code
      result
    Output
      # A tibble: 1 x 3
        check               passed message                                            
        <chr>               <lgl>  <chr>                                              
      1 matrix_non_negative TRUE   All {.arg trans_constraint} values are greater tha~

# check_matrix_row_sum works with complete rows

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
      result
    Output
      # A tibble: 4 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  Some complete rows sums are not equal to 1            
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equal to {.fie~
      4 vec_complete_sum FALSE  Row 3: {.emph complete} row with a sum not equal to {~

# check_matrix_row_sum with tolerance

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
      result
    Output
      # A tibble: 4 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   All complete rows sums are equal to 1                 
      2 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~
      3 vec_complete_sum TRUE   Row 2: {.emph complete} row with a sum equal to {.fie~
      4 vec_complete_sum TRUE   Row 3: {.emph complete} row with a sum equal to {.fie~

# check_matrix_row_sum works with incomplete rows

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

# check_matrix_row_sum with a mix of complete and incomplete rows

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

