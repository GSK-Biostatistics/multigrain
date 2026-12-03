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
safe_cast_to_double <- function(x) {
    check_numeric(x, allow_na = TRUE, allow_null = TRUE)

    if (!is.null(x)) {
        storage.mode(x) <- "double"
    }

    x
}
