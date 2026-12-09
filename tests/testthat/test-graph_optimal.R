# to ensure consistent cli output (prevents local vs GHA whitespace differences)
cli::start_app()
on.exit(cli::stop_app(), add = TRUE)

test_that("new_graph_optimal", {
    go <- new_graph_optimal()

    expect_s3_class(go, "multigrain_graph_optimal")

    expect_named(
        go,
        c(
            "hyp_weight",
            "trans_matrix",
            "constraints",
            "trial_success",
            "families",
            "power",
            "solution",
            "global_search",
            "control",
            "global_output",
            "local_output",
            "start_graph"
        )
    )
})

test_that("graph_optimal", {
    graph_opt <- graph_optimal(
        hyp_weight = c(0.1, 0.2, 0.3, 0.4),
        trans_matrix = matrix(
            c(
                0, 0.1, 0.2, 0.7,
                0.2, 0, 0.4, 0.4,
                0.5, 0.1, 0, 0.4,
                0.8, 0.1, 0.1, 0
            ),
            nrow = 4
        )
    )

    expect_s3_class(graph_opt, "multigrain_graph_optimal")
})

test_that("graph_optimal with solution", {
    expect_no_error(
        new_graph_optimal(
            solution = list(
                opt_source = "local",
                graph_valid = c(
                    local = TRUE,
                    global = FALSE
                )
            )
        )
    )
})

test_that("graph_optimal with global_search", {
    expect_no_error(
        new_graph_optimal(
            global_search = TRUE
        )
    )
})

test_that("graph_optimal_get_control", {
    graph_custom_power <- readRDS(test_path("data", "graph_custom_power.rds"))

    graph_opt_ctrl <- graph_optimal_get_control(graph_custom_power)

    expect_s3_class(graph_opt_ctrl, "multigrain_control")

    expect_identical(
        graph_opt_ctrl$nsim_local,
        100000L
    )

    expect_identical(
        graph_opt_ctrl$nsim_global,
        50000L
    )

    expect_identical(
        graph_opt_ctrl$local_opt,
        list(
            algorithm = "NLOPT_LN_COBYLA",
            xtol_rel = 5e-08,
            xtol_abs = 5e-09,
            maxeval = 5000,
            print_level = 1L
        )
    )

    expect_identical(
        graph_opt_ctrl$global_opt,
        list(
            pcrossover = 0.2,
            pmutation = 0.8,
            maxiter = 1e+05,
            popSize = 200L,
            run = 200,
            monitor = TRUE,
            optimArgs = list(
                method = "Nelder-Mead",
                poptim = 0.2,
                pressel = 0.6
            )
        )
    )
})

test_that("summarise helpers", {
    expect_snapshot(
        summarise_solution_source(NULL)
    )

    expect_snapshot(
        summarise_power_object(NULL)
    )

    expect_snapshot({
        summarise_solution_source(
            list(
                opt_source = "GA"
            )
        )
    })

    expect_snapshot({
        summarise_solution_source(
            list(
                opt_source = "GA_minN"
            )
        )
    })

    expect_snapshot({
        summarise_solution_source(
            list(
                opt_source = "foo"
            )
        )
    })
})

test_that("graph_optimal print & summary methods", {
    disjunctive_3m_power <- trial_success(r1 || r2 || r3, verbose = "silent")

    obj <- graph_optimal(
        hyp_weight = c(H1 = 0.5, H2 = 0.3, H3 = 0.2),
        trans_matrix = diag(3),
        trial_success = disjunctive_3m_power,
        power = list(trial_success = 0.85),
        solution = list(
            opt_source = "local",
            graph_valid = c(
                local = TRUE,
                global = TRUE
            )
        ),
        global_search = FALSE
    )
    expect_snapshot(print(obj))
    expect_null(print.multigrain_graph_optimal(NULL))

    expect_snapshot(summary(obj))
    expect_null(summary.multigrain_graph_optimal(NULL))

    graph_custom_power <- readRDS(test_path("data", "graph_custom_power.rds"))

    expect_snapshot(print(graph_custom_power))
    expect_snapshot(summary(graph_custom_power))

    expect_snapshot(print(graph_optimal_example))
    expect_snapshot(summary(graph_optimal_example))
})

test_that("is_graph_optimal", {
    graph_custom_power <- readRDS(test_path("data", "graph_custom_power.rds"))

    expect_true(is_graph_optimal(graph_custom_power))
    expect_false(is_graph_optimal("foo"))
})

test_that("check_graph_optimal", {
    graph_custom_power <- readRDS(test_path("data", "graph_custom_power.rds"))

    expect_no_error(
        check_graph_optimal(
            graph_custom_power
        )
    )

    expect_error(
        check_graph_optimal(2),
        "`2` must be a multigrain graph optimal object, not the number 2."
    )
})

test_that("graph_optimal print & summary methods with families", {
    trans_matrix <- matrix(c(0, 1, 1, 0), nrow = 2)
    dimnames(trans_matrix) <- list(
        c("primary", "secondary"),
        c("primary", "secondary")
    )

    obj <- graph_optimal(
        hyp_weight = c(primary = 1, secondary = 0),
        trans_matrix = trans_matrix,
        families = family_spec(
            list(primary = 1, secondary = 2:3),
            test = "hommel"
        ),
        power = list(
            local_power = c(0.9, 0.7, 0.6),
            exp_rejections = 2.2,
            disj_power = 0.9,
            conj_power = 0.5,
            family_power = c(primary = 0.9, secondary = 0.5),
            trial_success = 0.85
        ),
        global_search = FALSE
    )

    expect_s3_class(obj$families, "multigrain_family_spec")
    expect_snapshot(print(obj))
    expect_snapshot(summary(obj))
})
