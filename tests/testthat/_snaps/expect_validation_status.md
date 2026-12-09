# expect_validation_status derives `check` when not supplied

    Code
      expr_to_print
    Output
      validate_vec_dummy(TRUE)
    Code
      result
    Output
      # A tibble: 1 x 3
        check     passed message  
        <chr>     <lgl>  <chr>    
      1 vec_dummy TRUE   it passed

# expect_validation_status accepts an explicit `check`

    Code
      expr_to_print
    Output
      validate_vec_dummy(FALSE)
    Code
      result
    Output
      # A tibble: 1 x 3
        check     passed message  
        <chr>     <lgl>  <chr>    
      1 vec_dummy FALSE  it failed

# expect_validation_pass works

    Code
      expr_to_print
    Output
      validate_vec_dummy(TRUE)
    Code
      result
    Output
      # A tibble: 1 x 3
        check     passed message  
        <chr>     <lgl>  <chr>    
      1 vec_dummy TRUE   it passed

# expect_validation_fail works

    Code
      expr_to_print
    Output
      validate_vec_dummy(FALSE)
    Code
      result
    Output
      # A tibble: 1 x 3
        check     passed message  
        <chr>     <lgl>  <chr>    
      1 vec_dummy FALSE  it failed

# expect_validation_pass & _fail forward an explicit `check`

    Code
      expr_to_print
    Output
      validate_vec_dummy(TRUE)
    Code
      result
    Output
      # A tibble: 1 x 3
        check     passed message  
        <chr>     <lgl>  <chr>    
      1 vec_dummy TRUE   it passed

---

    Code
      expr_to_print
    Output
      validate_vec_dummy(FALSE)
    Code
      result
    Output
      # A tibble: 1 x 3
        check     passed message  
        <chr>     <lgl>  <chr>    
      1 vec_dummy FALSE  it failed

