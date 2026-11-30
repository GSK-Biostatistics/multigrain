# Low-level constructor --------------------------------------------------

new_multigrain_graph <- function(
    hyp_weight = double(),
    trans_matrix = matrix(double()),
    sum_to_one_constraint = TRUE,
    tolerance = sqrt(.Machine$double.eps)
) {
    stopifnot(
        is.double(hyp_weight),
        is.double(trans_matrix),
        is.matrix(trans_matrix),
        is.logical(sum_to_one_constraint),
        is.double(tolerance)
    )

    structure(
        list(
            hyp_weight = hyp_weight,
            trans_matrix = trans_matrix
        ),
        class = "multigrain_graph",
        m = length(hyp_weight),
        tolerance = tolerance
    )
}


# User-facing constructor ------------------------------------------------
multigrain_graph <- function(
    hyp_weight = double(),
    trans_matrix = matrix(double()),
    sum_to_one_constraint = TRUE,
    tolerance = sqrt(.Machine$double.eps),
    diagnose = FALSE
) {
    check_double(hyp_weight)
    check_double_matrix(trans_matrix)
    check_logical(sum_to_one_constraint)
    rlang::check_number_decimal(tolerance, min = 0)
    check_logical(diagnose, allow_na = FALSE)

    validate_multigrain_graph(
        new_multigrain_graph(
            hyp_weight = hyp_weight,
            trans_matrix = trans_matrix,
            sum_to_one_constraint = sum_to_one_constraint,
            tolerance = tolerance
        ),
        diagnose = diagnose
    )
}


## Helpers ---------------------------------------------------------------
is_multigrain_graph <- function(x) {
    inherits(x, "multigrain_graph")
}

check_multigrain_graph <- function(
    graph,
    arg = rlang::caller_arg(graph),
    call = rlang::caller_env(),
    allow_null = FALSE
) {
    if (!missing(graph)) {
        if (is_multigrain_graph(graph)) {
            return(invisible(NULL))
        }

        if (allow_null && is.null(graph)) {
            return(invisible(NULL))
        }
    }

    rlang::stop_input_type(
        graph,
        "a multigrain graph object",
        allow_null = allow_null,
        arg = arg,
        call = call
    )
}


# Extraction helpers -----------------------------------------------------

#' Get the `multigrain_graph` dimensions
#'
#' @param graph A `multigrain_graph` object.
#'
#' @returns An integer representing the number of hypotheses.
#' @noRd
graph_get_m <- function(graph) {
    check_multigrain_graph(graph)

    attr(graph_constraint, "m")
}


#' Get the `multigrain_graph` validation status
#'
#' @param graph A `multigrain_graph` object.
#'
#' @returns A `tibble` with 3 columns:
#'     * `check`: the name of the check (string);
#'     * `passed`: boolean indicating whether the check passed or failed;
#'     * `message`: message to print (string).
#'
#' @noRd
graph_get_validation_status <- function(graph) {
    check_multigrain_graph(graph)

    attr(graph, "validation_status")
}

#' Get the `multigrain_graph` tolerance
#'
#' @param graph A `multigrain_graph` object.
#'
#' @returns A double representing the tolerance.
#'
#' @noRd
graph_get_tolerance <- function(graph) {
    check_multigrain_graph(graph)

    attr(graph, "tolerance")
}
