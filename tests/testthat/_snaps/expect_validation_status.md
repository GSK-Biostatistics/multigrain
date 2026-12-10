# expect_validation_status derives `check` when not supplied

    Code
      expr_to_print
    Output
      validate_vec_dummy(TRUE)
    Code
      print_validation_status(result)
    Message
      v it passed

# expect_validation_status accepts an explicit `check`

    Code
      expr_to_print
    Output
      validate_vec_dummy(FALSE)
    Code
      print_validation_status(result)
    Message
      x it failed

# expect_validation_pass works

    Code
      expr_to_print
    Output
      validate_vec_dummy(TRUE)
    Code
      print_validation_status(result)
    Message
      v it passed

# expect_validation_fail works

    Code
      expr_to_print
    Output
      validate_vec_dummy(FALSE)
    Code
      print_validation_status(result)
    Message
      x it failed

# expect_validation_pass & _fail forward an explicit `check`

    Code
      expr_to_print
    Output
      validate_vec_dummy(TRUE)
    Code
      print_validation_status(result)
    Message
      v it passed

---

    Code
      expr_to_print
    Output
      validate_vec_dummy(FALSE)
    Code
      print_validation_status(result)
    Message
      x it failed

