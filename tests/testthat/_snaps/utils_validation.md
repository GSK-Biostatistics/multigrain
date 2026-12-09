# print_validation_status works

    Code
      print_validation_status(status)
    Message
      v ok
      x not ok
      x another one bites the dust

# aggregate_row_sum_results

    Code
      aggregate_row_sum_results(check_results_df)
    Output
      # A tibble: 1 x 3
        check            passed message                                               
        <chr>            <lgl>  <chr>                                                 
      1 vec_complete_sum TRUE   All {.emph complete} row sums are equal to {.field 1}.

---

    Code
      aggregate_row_sum_results(results_df)
    Output
      # A tibble: 2 x 3
        check              passed message                                             
        <chr>              <lgl>  <chr>                                               
      1 vec_complete_sum   FALSE  Some {.emph complete} row sums are not equal to {.f~
      2 vec_incomplete_sum FALSE  Some {.emph incomplete} row sums are greater than o~

