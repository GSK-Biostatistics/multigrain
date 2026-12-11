# validation_status complains with mismatched lengths

    Code
      validation_status(check = c("a", "b"), passed = c(TRUE, FALSE), message = c(
        "ok", "not ok"), is_detail = c(FALSE, FALSE, FALSE))
    Condition
      Error in `validation_status()`:
      ! `check`, `passed`, `message` and `is_detail` must have the same length.

# print.validation_status works

    Code
      print(status)
    Message
      v ok
      x not ok
      x another one bites the dust

# print.validation_status indents Row detail lines

    Code
      print(status)
    Message
      v Overall check passed
        * Row 1: failed something
        * Row 2: ok

