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
      1 vec_incomplete_sum TRUE   "All {.emph incomplete} {.arg trans_const~ FALSE    
      2 vec_incomplete_sum TRUE   "Row 1: [0, 0, 0.8, NA, NA] has a sum of ~ TRUE     
      3 vec_incomplete_sum TRUE   "Row 5: [0, 0.9, NA, NA, 0] has a sum of ~ TRUE     
      4 vec_complete_sum   FALSE  "One or more {.emph complete} {.arg trans~ FALSE    
      5 vec_complete_sum   FALSE  "Row 2: [0, 0, 0.4, 0.2, 0.5] has a sum o~ TRUE     
      6 vec_complete_sum   TRUE   "Row 3: [0, 0.4, 0, 0.6, 0] has a sum of ~ TRUE     
      7 vec_complete_sum   TRUE   "Row 4: [0, 0, 0, 0, 1] has a sum of \\\n~ TRUE     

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

# aggregate_upper_bound_results - all rows pass validation

    Code
      tibble::as_tibble(agg_check_results)
    Output
      # A tibble: 1 x 4
        check           passed message                                       is_detail
        <chr>           <lgl>  <chr>                                         <lgl>    
      1 vec_upper_bound TRUE   All `trans_constraint` values are less than ~ FALSE    

---

    Code
      print(agg_check_results)
    Message
      v All `trans_constraint` values are less than or equal to 1.

# aggregate_upper_bound_results - some rows fail validation

    Code
      tibble::as_tibble(agg_check_results)
    Output
      # A tibble: 1 x 4
        check           passed message                                       is_detail
        <chr>           <lgl>  <chr>                                         <lgl>    
      1 vec_upper_bound FALSE  One or more `trans_constraint` values are gr~ FALSE    

---

    Code
      print(agg_check_results)
    Message
      x One or more `trans_constraint` values are greater than 1.

# process_upper_bound_results - some rows pass and some fail

    Code
      tibble::as_tibble(processed_check_results)
    Output
      # A tibble: 6 x 4
        check           passed message                                       is_detail
        <chr>           <lgl>  <chr>                                         <lgl>    
      1 vec_upper_bound FALSE  "One or more `trans_constraint` values are g~ FALSE    
      2 vec_upper_bound TRUE   "Row 1: [0, 0, 0.8, NA, NA] all values are \~ TRUE     
      3 vec_upper_bound FALSE  "Row 2: [0, 0, 0.4, 1.2, 0.5] has \\\n      ~ TRUE     
      4 vec_upper_bound TRUE   "Row 3: [0, 0.4, 0, 0.6, 0] all values are \~ TRUE     
      5 vec_upper_bound TRUE   "Row 4: [0, 0, 0, 0, 1] all values are \\\n ~ TRUE     
      6 vec_upper_bound TRUE   "Row 5: [0, 0, NA, NA, 0] all values are \\\~ TRUE     

---

    Code
      print(processed_check_results)
    Message
      x One or more `trans_constraint` values are greater than 1.
        * Row 1: [0, 0, 0.8, NA, NA] all values are less than or equal to 1.
        * Row 2: [0, 0, 0.4, 1.2, 0.5] has 1 value greater than 1: 1.2.
        * Row 3: [0, 0.4, 0, 0.6, 0] all values are less than or equal to 1.
        * Row 4: [0, 0, 0, 0, 1] all values are less than or equal to 1.
        * Row 5: [0, 0, NA, NA, 0] all values are less than or equal to 1.

# aggregate_non_negative_results - all rows pass validation

    Code
      tibble::as_tibble(agg_check_results)
    Output
      # A tibble: 1 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_non_negative TRUE   All `trans_constraint` values are greater t~ FALSE    

---

    Code
      print(agg_check_results)
    Message
      v All `trans_constraint` values are greater than or equal to 0.

# aggregate_non_negative_results - some rows fail validation

    Code
      tibble::as_tibble(agg_check_results)
    Output
      # A tibble: 1 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_non_negative FALSE  One or more `trans_constraint` values are l~ FALSE    

---

    Code
      print(agg_check_results)
    Message
      x One or more `trans_constraint` values are less than 0.

# process_non_negative_results - some rows pass and some fail validation

    Code
      tibble::as_tibble(processed_check_results)
    Output
      # A tibble: 6 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_non_negative FALSE  "One or more `trans_constraint` values are ~ FALSE    
      2 vec_non_negative TRUE   "Row 1: [0, 0, 0.8, NA, NA] all values are ~ TRUE     
      3 vec_non_negative FALSE  "Row 2: [0, 0, 0.4, -0.2, 0.5] has \\\n    ~ TRUE     
      4 vec_non_negative TRUE   "Row 3: [0, 0.4, 0, 0.6, 0] all values are ~ TRUE     
      5 vec_non_negative TRUE   "Row 4: [0, 0, 0, 0, 1] all values are \\\n~ TRUE     
      6 vec_non_negative TRUE   "Row 5: [0, 0, NA, NA, 0] all values are \\~ TRUE     

---

    Code
      print(processed_check_results)
    Message
      x One or more `trans_constraint` values are less than 0.
        * Row 1: [0, 0, 0.8, NA, NA] all values are greater than or equal to 0.
        * Row 2: [0, 0, 0.4, -0.2, 0.5] has 1 value less than 0: -0.2.
        * Row 3: [0, 0.4, 0, 0.6, 0] all values are greater than or equal to 0.
        * Row 4: [0, 0, 0, 0, 1] all values are greater than or equal to 0.
        * Row 5: [0, 0, NA, NA, 0] all values are greater than or equal to 0.

