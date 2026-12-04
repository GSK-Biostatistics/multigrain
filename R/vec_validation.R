# Validate a vector is complete ------------------------------------------

validate_vec_complete <- function(
    x,
    arg_name = "hyp_weight"
) {
    passed <- !anyNA(x)
    if (passed) {
        msg <- glue::glue(
            "{{.arg {arg_name}}} does not contain missing values."
        )
    } else {
        msg <- glue::glue(
            "{{.arg {arg_name}}} contains missing values."
        )
    }

    check_result_tibble(
        check = as.character(glue::glue("{arg_name}_complete")),
        passed = passed,
        message = msg
    )
}
