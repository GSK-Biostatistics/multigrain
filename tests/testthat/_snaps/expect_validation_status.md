# expect_validation_status derives `check` from the call when not supplied

    Code
      cli::format_inline(result$message)
    Output
      [1] "it passed"

# expect_validation_status accepts an explicit `check`

    Code
      cli::format_inline(result$message)
    Output
      [1] "it failed"

# expect_validation_pass expects a passing result

    Code
      cli::format_inline(result$message)
    Output
      [1] "it passed"

# expect_validation_fail expects a failing result

    Code
      cli::format_inline(result$message)
    Output
      [1] "it failed"

# expect_validation_pass/fail forward an explicit `check`

    Code
      cli::format_inline(result$message)
    Output
      [1] "it passed"

---

    Code
      cli::format_inline(result$message)
    Output
      [1] "it failed"

