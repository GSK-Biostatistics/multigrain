validate_multigrain_graph <- function(
    x,
    sum_to_one_constraint = TRUE,
    verbose = "silent",
    error_on_fail = TRUE,
    call = rlang::caller_env()
) {
    verbose <- rlang::arg_match(verbose, values = verbosity_levels)

    hw_checks <- validate_hyp_weight(x)
    tm_checks <- validate_trans_matrix(
        x,
        sum_to_one_constraint = sum_to_one_constraint
    )

    status <- dplyr::bind_rows(
        hw_checks,
        tm_checks
    )

    attr(x, "validation_status") <- status

    valid_graph <- all_passed(status)
    attr(x, "valid") <- valid_graph

    if (verbose == "detail") {
        print(status)
    }

    if (error_on_fail && !valid_graph) {
        # we always print the failing checks (unless they are already printed
        # due to verbose == "detail")
        if (verbose != "detail") {
            status |>
                dplyr::filter(!.data$passed) |>
                print()
        }

        cli::cli_abort(
            "The supplied {.arg hyp_weight} and {.arg trans_matrix} do not \\
            build a valid graph.",
            call = call
        )
    }

    x
}

# hyp_weight validation -------------------------------------------------
validate_hyp_weight <- function(x) {
    hw <- x$hyp_weight
    arg_name <- "hyp_weight"
    tolerance <- graph_get_tolerance(x)

    hyp_weight_complete <- validate_vec_complete(hw, arg_name = arg_name)

    hyp_weight_upper_bound <- validate_vec_upper_bound(
        hw,
        arg_name = arg_name,
        tolerance = tolerance
    )

    hyp_weight_non_negative <- validate_vec_non_negative(
        hw,
        arg_name = arg_name
    )

    hyp_weight_sum <- validate_vec_sum(
        hw,
        arg_name = arg_name,
        tolerance = tolerance
    )

    dplyr::bind_rows(
        hyp_weight_complete,
        hyp_weight_upper_bound,
        hyp_weight_non_negative,
        hyp_weight_sum
    )
}

# trans-matrix validation -----------------------------------------------
validate_trans_matrix <- function(x, sum_to_one_constraint = TRUE) {
    tm <- x$trans_matrix
    arg_name <- "trans_matrix"

    tolerance <- graph_get_tolerance(x)
    m <- graph_get_m(x)

    tm_square <- validate_matrix_square(tm, arg_name = arg_name)

    tm_dims <- validate_matrix_dims(
        tm,
        m = m,
        arg_name = arg_name
    )

    tm_complete <- validate_matrix_complete(tm, arg_name = arg_name)

    tm_diagonal <- validate_matrix_diagonal(tm, arg_name = arg_name)

    tm_upper_bound <- validate_matrix_upper_bound(
        tm,
        arg_name = arg_name,
        tolerance = tolerance
    )

    tm_non_negative <- validate_matrix_non_negative(tm, arg_name = arg_name)

    output <- dplyr::bind_rows(
        tm_square,
        tm_dims,
        tm_complete,
        tm_diagonal,
        tm_upper_bound,
        tm_non_negative
    )

    if (sum_to_one_constraint) {
        tm_row_sums <- validate_matrix_row_sum(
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
