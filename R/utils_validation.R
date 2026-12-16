vec_values_to_string <- function(x) {
    values_string <- x |>
        str_trunc_light() |>
        # we need to use paste() since NAs are contagious in {glue}
        paste(collapse = ", ")

    paste0("[", values_string, "]")
}
