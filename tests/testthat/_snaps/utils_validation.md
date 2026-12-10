# aggregate_row_sum_results

    Code
      aggregate_row_sum_results(check_results_df)
    Output
      # A tibble: 1 x 4
        check            passed message                                      is_detail
        <chr>            <lgl>  <chr>                                        <lgl>    
      1 vec_complete_sum TRUE   All {.emph complete} row sums are equal to ~ FALSE    

---

    Code
      aggregate_row_sum_results(results_df)
    Output
      # A tibble: 2 x 4
        check              passed message                                    is_detail
        <chr>              <lgl>  <chr>                                      <lgl>    
      1 vec_complete_sum   FALSE  Some {.emph complete} row sums are not eq~ FALSE    
      2 vec_incomplete_sum FALSE  Some {.emph incomplete} row sums are grea~ FALSE    

