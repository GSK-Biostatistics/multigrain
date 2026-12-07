# expect_validation_status derives `check` when not supplied

    Code
      cli::format_inline(result$message)
    Output
      [1] "it passed"

# expect_validation_status accepts an explicit `check`

    Code
      cli::format_inline(result$message)
    Output
      [1] "it failed"

# expect_validation_pass works

    Code
      cli::format_inline(result$message)
    Output
      [1] "it passed"

# expect_validation_fail works

    Code
      cli::format_inline(result$message)
    Output
      [1] "it failed"

# expect_validation_pass & _fail forward an explicit `check`

    Code
      cli::format_inline(result$message)
    Output
      [1] "it passed"

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "it failed"

