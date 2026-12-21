# diagnosis helper functions ----------------------------------------------

#' Decompose a matrix into its rows
#'
#' Used for pulling out rows that do not match expectations, in preparation for
#' printing.
#'
#' @param x (numeric matrix)
#'
#' @returns A list of vectors each representing a matrix row.
#' @noRd
pull_rows <- function(x) {
    #  x is a transition matrix
    purrr::map(
        seq_len(nrow(x)),
        pull_row,
        x
    )
}

#' Pull/ extract a matrix row
#'
#' @param row (numeric) row to extract
#' @param x (matrix) matrix to extract row from
#'
#' @returns A vector representing the values in the given matrix row.
#' @noRd
pull_row <- function(row, x) {
    x[row, ]
}

# we do not want to depend on stringr just for stringr::str_trunc. this is a
# lighter version doing only what we need with base R

#' Truncate a vector to a given number of characters
#'
#' Unlike `stringr::str_trunc()`, `str_trunc_light()` only truncates to the
#' right.
#'
#' @param x A vector, either character or something that can be cast to
#'   character.
#' @param width A scalar integerish the desired output width/length of the
#'   string.
#' @param ellipsis A character scalar to indicate content has been removed.
#'
#' @returns A character vector of truncated values.
#'
#' @noRd
#'
#' @examples
#' str_trunc_light(0.000000434)
str_trunc_light <- function(
    x,
    width = 7,
    ellipsis = "..."
) {
    withr::local_options(list(scipen = 999))
    x <- as.character(x)

    out <- x
    is_na <- is.na(x)
    num_char <- nchar(x)
    keep <- pmax(width - nchar(ellipsis), 0L)
    needs_trunc <- !is_na & num_char > width

    out[needs_trunc] <- paste0(substr(x[needs_trunc], 1L, keep), ellipsis)

    out[is_na] <- NA_character_
    out
}
