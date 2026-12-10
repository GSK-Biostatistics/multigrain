# aggregate_row_sum_results - all rows fail validation

    Code
      tibble::as_tibble(agg_check_results)
    Output
      # A tibble: 2 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_complete_sum   FALSE  One or more {.emph complete} {.arg trans_~ FALSE    
      2 vec_incomplete_sum FALSE  One or more {.emph incomplete} {.arg tran~ FALSE    

---

    Code
      print(agg_check_results)
    Message
      x One or more complete `trans_constraint` rows do not sum up to 1.
      x One or more incomplete `trans_constraint` rows do not have a sum less than 1.

# aggregate_row_sum_results - all rows pass validation

    Code
      tibble::as_tibble(agg_check_results)
    Output
      # A tibble: 2 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_complete_sum   TRUE   All {.emph complete} {.arg trans_constrai~ FALSE    
      2 vec_incomplete_sum TRUE   All {.emph incomplete} {.arg trans_constr~ FALSE    

---

    Code
      print(agg_check_results)
    Message
      v All complete `trans_constraint` rows sum up to 1.
      v All incomplete `trans_constraint` rows have a sum less than 1.

# process_row_sum_results - some rows pass and some fail validation

    Code
      tibble::as_tibble(processed_check_results)
    Output
      # A tibble: 7 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_incomplete_sum TRUE   All {.emph incomplete} {.arg trans_constr~ FALSE    
      2 vec_incomplete_sum TRUE   Row 1: [0, 0, 0.8, NA, NA] has a sum of {~ TRUE     
      3 vec_incomplete_sum TRUE   Row 5: [0, 0.9, NA, NA, 0] has a sum of {~ TRUE     
      4 vec_complete_sum   FALSE  One or more {.emph complete} {.arg trans_~ FALSE    
      5 vec_complete_sum   FALSE  Row 2: [0, 0, 0.4, 0.2, 0.5] has a sum of~ TRUE     
      6 vec_complete_sum   TRUE   Row 3: [0, 0.4, 0, 0.6, 0] has a sum of {~ TRUE     
      7 vec_complete_sum   TRUE   Row 4: [0, 0, 0, 0, 1] has a sum of {.fie~ TRUE     

---

    Code
      print(processed_check_results)
    Message
      v All incomplete `trans_constraint` rows have a sum less than 1.
        * Row 1: [0, 0, 0.8, NA, NA] has a sum of 0.8.
        * Row 5: [0, 0.9, NA, NA, 0] has a sum of 0.9.
      x One or more complete `trans_constraint` rows do not sum up to 1.
        * Row 2: [0, 0, 0.4, 0.2, 0.5] has a sum of 1.1.
        * Row 3: [0, 0.4, 0, 0.6, 0] has a sum of 1.
        * Row 4: [0, 0, 0, 0, 1] has a sum of 1.

