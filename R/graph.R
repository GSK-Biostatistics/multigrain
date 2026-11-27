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
