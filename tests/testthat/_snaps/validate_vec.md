# validate_vec_complete works

    Code
      expr_to_print
    Output
      validate_vec_complete(c(0, 0, 0))
    Code
      result
    Output
      # A tibble: 1 x 3
        check        passed message                                               
        <chr>        <lgl>  <chr>                                                 
      1 vec_complete TRUE   {.arg hyp_constraint} does not contain missing values.

---

    Code
      expr_to_print
    Output
      validate_vec_complete(c(0, 0, 0, NA))
    Code
      result
    Output
      # A tibble: 1 x 3
        check        passed message                                       
        <chr>        <lgl>  <chr>                                         
      1 vec_complete FALSE  {.arg hyp_constraint} contains missing values.

# validate_vec_upper_bound works

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 0))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 vec_upper_bound TRUE   All {.arg hyp_constraint} values are less than or equa~

---

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 1.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 vec_upper_bound FALSE  Some {.arg hyp_constraint} values are greater than {.f~

# validate_vec_upper_bound with NAs

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 0, NA))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 vec_upper_bound TRUE   All {.arg hyp_constraint} values are less than or equa~

# validate_vec_upper_bound with tolerance

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 1.0001))
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 vec_upper_bound FALSE  Some {.arg hyp_constraint} values are greater than {.f~

---

    Code
      expr_to_print
    Output
      validate_vec_upper_bound(c(0, 0, 1.0001), tolerance = 0.001)
    Code
      result
    Output
      # A tibble: 1 x 3
        check           passed message                                                
        <chr>           <lgl>  <chr>                                                  
      1 vec_upper_bound TRUE   All {.arg hyp_constraint} values are less than or equa~

# validate_vec_non_negative works

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0, 0), arg_name = "hyp_weight")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_non_negative TRUE   All {.arg hyp_weight} values are greater than or equa~

---

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0, -0.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_non_negative FALSE  Some {.arg hyp_constraint} values are less than {.fie~

# validate_vec_non_negative with NAs

    Code
      expr_to_print
    Output
      validate_vec_non_negative(c(0, 0, 0, NA), arg_name = "hyp_weight")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_non_negative TRUE   All {.arg hyp_weight} values are greater than or equa~

# validate_vec_complete_sum works

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   The sum of the {.emph complete} {.arg hyp_constraint}~

---

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0))
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  The sum of the {.emph complete} {.arg hyp_constraint}~

# validate_vec_complete_sum with tolerance

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  The sum of the {.emph complete} {.arg hyp_constraint}~

---

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), tolerance = 1e-04)
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   The sum of the {.emph complete} {.arg hyp_constraint}~

# validate_vec_complete_sum with a matrix row

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~

---

    Code
      expr_to_print
    Output
      validate_vec_complete_sum(c(0, 0.2, 0.3, 0.4, 0), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  Row 1: {.emph complete} row with a sum not equal to {~

# validate_vec_incomplete_sum works

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA))
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum TRUE   The sum of the {.emph incomplete} {.arg hyp_constra~

---

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum FALSE  The sum of the {.emph incomplete} {.arg hyp_constra~

# validate_vec_incomplete_sum with a matrix row

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum TRUE   Row 1: {.emph incomplete} row with a sum less than ~

---

    Code
      expr_to_print
    Output
      validate_vec_incomplete_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum FALSE  Row 1: {.emph incomplete} row with a sum greater th~

# vec_sum dispatches to the correct function

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   The sum of the {.emph complete} {.arg hyp_constraint}~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0))
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  The sum of the {.emph complete} {.arg hyp_constraint}~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  The sum of the {.emph complete} {.arg hyp_constraint}~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), tolerance = 1e-04)
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   The sum of the {.emph complete} {.arg hyp_constraint}~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA))
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum TRUE   The sum of the {.emph incomplete} {.arg hyp_constra~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1))
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum FALSE  The sum of the {.emph incomplete} {.arg hyp_constra~

# vec_sum with matrix row

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  Row 1: {.emph complete} row with a sum not equal to {~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum FALSE  Row 1: {.emph complete} row with a sum not equal to {~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(1e-04, 0.2, 0.3, 0.4, 0.1), tolerance = 1e-04, 
          arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   Row 1: {.emph complete} row with a sum equal to {.fie~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, 0, NA, NA), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum TRUE   Row 1: {.emph incomplete} row with a sum less than ~

---

    Code
      expr_to_print
    Output
      validate_vec_sum(c(0, 0.2, 0.3, 0.4, NA, 0.1), arg_name = "trans_matrix")
    Code
      result
    Output
      # A tibble: 1 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum FALSE  Row 1: {.emph incomplete} row with a sum greater th~

