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

is_valid_multigrain_graph <- function(x) {
    check_multigrain_graph(x)

    isTRUE(attr(x, "valid"))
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
