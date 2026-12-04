# Low-level constructor --------------------------------------------------

# Low-level constructor --------------------------------------------------

new_multigrain_graph <- function(
    hyp_weight = double(),
    trans_matrix = matrix(double()),
    tolerance = sqrt(.Machine$double.eps)
) {
    stopifnot(
        is.double(hyp_weight),
        is.double(trans_matrix),
        is.matrix(trans_matrix),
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


# Higher-level helper (potentially user-facing) --------------------------

# we could make this user-facing if the user is expected to supply a
# `multigrain_graph` object to functions such as `calc_power_pvals()`. we'd need
# to drop the `call` argument if we did

# Higher-level helper (potentially user-facing) --------------------------

# we could make this user-facing if the user is expected to supply a
# `multigrain_graph` object to functions such as `calc_power_pvals()`. we'd need
# to drop the `call` argument if we did

multigrain_graph <- function(
    hyp_weight = double(),
    trans_matrix = matrix(double()),
    tolerance = sqrt(.Machine$double.eps),
    tolerance = sqrt(.Machine$double.eps),
    sum_to_one_constraint = TRUE,
    error_on_fail = TRUE,
    verbose = "silent",
    call = rlang::caller_env()
) {
    check_numeric(hyp_weight)
    hyp_weight <- safe_cast_to_double(hyp_weight)

    check_numeric_matrix(trans_matrix)
    trans_matrix <- safe_cast_to_double(trans_matrix)

    rlang::check_number_decimal(tolerance, min = 0)
    tolerance <- as.double(tolerance)

    check_logical(sum_to_one_constraint, allow_na = FALSE)
    check_logical(error_on_fail, allow_na = FALSE)
    verbose <- rlang::arg_match(verbose, values = verbosity_levels)

    validate_multigrain_graph(
        new_multigrain_graph(
            hyp_weight = hyp_weight,
            trans_matrix = trans_matrix,
            tolerance = tolerance
        ),
        sum_to_one_constraint = sum_to_one_constraint,
        error_on_fail = error_on_fail,
        verbose = verbose,
        call = call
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


# Accessors --------------------------------------------------------------

#' Get the `multigrain_graph` dimensions
#'
#' @param graph A `multigrain_graph` object.
#'
#' @returns An integer representing the number of hypotheses.
#' @noRd
graph_get_m <- function(graph) {
    check_multigrain_graph(graph)

    attr(graph, "m")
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

#' Query the `multigrain_graph` "valid" property
#'
#' @param graph A `multigrain_graph` object.
#'
#' @returns `TRUE` or `FALSE`
#'
#' @noRd
is_valid_multigrain_graph <- function(x) {
    check_multigrain_graph(x)

    isTRUE(attr(x, "valid"))
}

# Print method -----------------------------------------------------------
#' @export
print.multigrain_graph <- function(x, ...) {
    if (is.null(x)) {
        return()
    }

    cli::cat_line(cli::format_inline("{.cls {class(x)}}"))

    cli::cat_line("Hypothesis weights:")
    print(x$hyp_weight)
    cli::cat_line()
    cli::cat_line("Transition matrix:")
    print(x$trans_matrix)

    invisible(x)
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
validate_multigrain_graph <- function(
    x,
    sum_to_one_constraint = TRUE,
    verbose = "silent",
    error_on_fail = TRUE,
    call = rlang::caller_env()
) {
    verbose <- rlang::arg_match(verbose, values = verbosity_levels)

    checks <- list(
        hyp_weight = validate_hyp_weight(x),
        trans_matrix = validate_trans_matrix(
            x,
            sum_to_one_constraint = sum_to_one_constraint
        )
    )

    status <- purrr::list_rbind(checks)
    attr(x, "validation_status") <- status

    valid_graph <- all(status$passed)
    attr(x, "valid") <- valid_graph

    if (verbose == "detail") {
        print_validation_status(status)
    }

    if (error_on_fail && !valid_graph) {
        failed_messages <- status |>
            dplyr::filter(!.data$passed) |>
            dplyr::pull(message)

        cli::cli_abort(
            c(
                "The supplied {.arg hyp_weight} and {.arg trans_matrix} do \\
                not build a valid graph.",
                rlang::set_names(failed_messages, "x")
            ),
            call = call
        )
    }

    x
}


# hyp_weight validation --------------------------------------------------
validate_hyp_weight <- function(x) {
    tolerance <- graph_get_tolerance(x)
    arg_name <- "hyp_weight"
    hw <- x$hyp_weight

    hyp_weight_complete <- validate_vec_complete(hw, arg_name = arg_name)

    hyp_weight_gt1 <- validate_vec_gt1(
        hw,
        arg_name = arg_name,
        tolerance = tolerance
    )

    hyp_weight_lt0 <- validate_vec_lt0(hw, arg_name = arg_name)

    hyp_weight_sum <- validate_vec_sum(
        hw,
        arg_name = arg_name,
        tolerance = tolerance
    )

    dplyr::bind_rows(
        hyp_weight_complete,
        hyp_weight_gt1,
        hyp_weight_lt0,
        hyp_weight_sum
    )
}


# trans-matrix validation ------------------------------------------------
validate_trans_matrix <- function(x, sum_to_one_constraint = TRUE) {
    tm <- x$trans_matrix
    tolerance <- graph_get_tolerance(x)
    m <- graph_get_m(x)
    arg_name <- "trans_matrix"

    tm_square <- validate_matrix_square(tm, arg_name = arg_name)

    tm_dims <- validate_matrix_dims(
        tm,
        m = m,
        arg_name = arg_name
    )

    tm_complete <- validate_matrix_complete(tm, arg_name = arg_name)

    tm_diagonal <- validate_matrix_diagonal(tm, arg_name = arg_name)

    tm_gt1 <- validate_matrix_gt1(
        tm,
        arg_name = arg_name,
        tolerance = tolerance
    )

    tm_lt0 <- validate_matrix_lt0(tm, arg_name = arg_name)

    output <- dplyr::bind_rows(
        tm_square,
        tm_dims,
        tm_complete,
        tm_diagonal,
        tm_gt1,
        tm_lt0
    )

    if (sum_to_one_constraint) {
        tm_row_sums <- validate_matrix_row_sums(
            tm,
            tolerance = tolerance,
            arg_name = arg_name
        )

        output <- dplyr::bind_rows(
            output,
            tm_row_sums
        )
    }

    output
}
