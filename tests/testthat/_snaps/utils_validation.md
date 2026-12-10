# print_validation_status works

    Code
      print_validation_status(status)
    Message
      v ok
      x not ok
      x another one bites the dust

# print_validation_status indents detail rows

    Code
      print_validation_status(status)
    Message
      v Overall check passed
        * Row 1: failed something
        * Row 2: ok

# aggregate_row_sum_results - all rows fail validation

    Code
      agg_check_results
    Output
      # A tibble: 2 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_complete_sum   FALSE  One or more {.emph complete} {.arg trans_constraint~
      2 vec_incomplete_sum FALSE  One or more {.emph incomplete} {.arg trans_constrai~

---

    Code
      print_validation_status(agg_check_results)
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
      x One or more incomplete `trans_constraint` rows do not have a sum less than 1.

---

    Code
      processed_check_results
    Output
      # A tibble: 6 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_complete_sum   FALSE  One or more {.emph complete} {.arg trans_constraint~
      2 vec_complete_sum   FALSE  Row 1: [0, 0.0001, 1, 0] has a sum of 1.0001.       
      3 vec_complete_sum   TRUE   Row 2: [0.5, 0, 0.5, 0] has a sum of {.field 1}.    
      4 vec_incomplete_sum FALSE  One or more {.emph incomplete} {.arg trans_constrai~
      5 vec_incomplete_sum FALSE  Row 3: [0.9, 0.1, 0, NA] has a sum of 1.            
      6 vec_incomplete_sum TRUE   Row 4: [NA, NA, 0.5, 0] has a sum of {.field 0.5}.  

---

    Code
      print_validation_status(processed_check_results)
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 1: [0, 0.0001, 1, 0] has a sum of 1.0001.
        * Row 2: [0.5, 0, 0.5, 0] has a sum of 1.
      x One or more incomplete `trans_constraint` rows do not have a sum less than 1.
        * Row 3: [0.9, 0.1, 0, NA] has a sum of 1.
        * Row 4: [NA, NA, 0.5, 0] has a sum of 0.5.

# aggregate_row_sum_results - all rows pass validation

    Code
      agg_check_results
    Output
      # A tibble: 2 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_complete_sum   TRUE   All {.emph complete} {.arg trans_constraint} rows s~
      2 vec_incomplete_sum TRUE   All {.emph incomplete} {.arg trans_constraint} rows~

---

    Code
      print_validation_status(agg_check_results)
    Message
      v All complete `trans_constraint` rows sum up to 1.
      v All incomplete `trans_constraint` rows have a sum less than 1.

# process_row_sum_results - some rows pass and some fail validation

    Code
      processed_check_results
    Output
      # A tibble: 7 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_incomplete_sum TRUE   All {.emph incomplete} {.arg trans_constraint} rows~
      2 vec_incomplete_sum TRUE   Row 1: [0, 0, 0.8, NA, NA] has a sum of {.field 0.8~
      3 vec_incomplete_sum TRUE   Row 5: [0, 0.9, NA, NA, 0] has a sum of {.field 0.9~
      4 vec_complete_sum   FALSE  One or more {.emph complete} {.arg trans_constraint~
      5 vec_complete_sum   FALSE  Row 2: [0, 0, 0.4, 0.2, 0.5] has a sum of 1.1.      
      6 vec_complete_sum   TRUE   Row 3: [0, 0.4, 0, 0.6, 0] has a sum of {.field 1}. 
      7 vec_complete_sum   TRUE   Row 4: [0, 0, 0, 0, 1] has a sum of {.field 1}.     

---

    Code
      print_validation_status(processed_check_results)
    Message
      v All incomplete `trans_constraint` rows have a sum less than 1.
        * Row 1: [0, 0, 0.8, NA, NA] has a sum of 0.8.
        * Row 5: [0, 0.9, NA, NA, 0] has a sum of 0.9.
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 2: [0, 0, 0.4, 0.2, 0.5] has a sum of 1.1.
        * Row 3: [0, 0.4, 0, 0.6, 0] has a sum of 1.
        * Row 4: [0, 0, 0, 0, 1] has a sum of 1.

