#' Safe cast to double
#'
#' Cast to double without dropping attributes. Useful when casting a named
#' vector or a matrix to double.
#'
#' @param x A numeric vector or matrix.
#'
#' @returns A double vector or matrix with preserved attributes.
#'
#' @noRd
safe_as_double <- function(x) {
    check_numeric(x, allow_na = TRUE)
    storage.mode(x) <- "double"

    x
}
