# Kernels for families of hypotheses (Maurer and Bretz 2014): the within-family
# adjustment `adjust_pvals_families()` and the shortcut
# `graph_shortcut_families()` / `graph_shortcut_families_parallel()`.
# Helpers (oracle, random partitions and graphs) are in helper-families.R.

### INPUTS ###

test_that("adjust_pvals_families validates family and test codes", {
    pvals <- matrix(stats::runif(30), nrow = 10, ncol = 3)

    expect_error(
        adjust_pvals_families(pvals, family = c(0L, 1L), test = c(0L, 0L)),
        "family must have length"
    )
    expect_error(
        adjust_pvals_families(pvals, family = c(0L, 1L, 2L), test = c(0L, 0L)),
        "family must take values"
    )
    expect_error(
        adjust_pvals_families(pvals, family = c(0L, 0L, 1L), test = c(0L, 4L)),
        "test must take values"
    )
    for (bad in list(NA_real_, NaN)) {
        p_bad <- pvals
        p_bad[1, 1] <- bad
        expect_error(
            adjust_pvals_families(
                p_bad,
                family = c(0L, 0L, 1L),
                test = c(0L, 0L)
            ),
            "must not contain NA or NaN"
        )
    }
})

test_that("graph_shortcut_families validates its inputs", {
    pvals <- matrix(stats::runif(30), nrow = 10, ncol = 3)
    w <- c(0.5, 0.5)
    G <- matrix(c(0, 1, 1, 0), nrow = 2)
    test2 <- c(0L, 0L) # all Hommel: `sequence` content is unused
    seq2 <- list(integer(0), integer(0))

    expect_error(
        graph_shortcut_families(
            pvals,
            c(0L, 0L, 1L),
            test2,
            seq2,
            0.025,
            w,
            diag(3)
        ),
        "M x M"
    )
    expect_error(
        graph_shortcut_families(pvals, c(0L, 1L), test2, seq2, 0.025, w, G),
        "family must have length"
    )
    expect_error(
        graph_shortcut_families(pvals, c(0L, 1L, 2L), test2, seq2, 0.025, w, G),
        "family must take values"
    )
    expect_error(
        graph_shortcut_families(pvals, c(0L, 0L, 0L), test2, seq2, 0.025, w, G),
        "at least one hypothesis"
    )
    expect_error(
        graph_shortcut_families(pvals, c(0L, 0L, 1L), 0L, seq2, 0.025, w, G),
        "test must have length"
    )
    expect_error(
        graph_shortcut_families(
            pvals,
            c(0L, 0L, 1L),
            c(0L, 4L),
            seq2,
            0.025,
            w,
            G
        ),
        "test must take values"
    )
    expect_error(
        graph_shortcut_families(
            pvals,
            c(0L, 0L, 1L),
            test2,
            list(integer(0)),
            0.025,
            w,
            G
        ),
        "sequence must have length"
    )
    expect_error(
        graph_shortcut_families(
            pvals, c(0L, 0L, 1L), c(3L, 0L), list(0L, integer(0)), 0.025, w, G
        ),
        "must list every hypothesis of family f exactly once"
    )
    expect_error(
        graph_shortcut_families(
            pvals,
            c(0L, 0L, 1L),
            c(3L, 0L),
            list(c(0L, 0L), integer(0)),
            0.025,
            w,
            G
        ),
        "must be a permutation of family f's own hypotheses"
    )
    expect_error(
        graph_shortcut_families_parallel(
            pvals,
            c(0L, 0L, 1L),
            test2,
            seq2,
            0.025,
            w,
            G,
            num_threads = 0
        ),
        "num_threads must be >= 1"
    )
    expect_error(
        graph_shortcut_families_parallel(
            pvals,
            c(0L, 0L, 1L),
            test2,
            seq2,
            0.025,
            w,
            G,
            num_threads = 1,
            grain_size = 0
        ),
        "grain_size must be >= 1"
    )
})

test_that(
    "graph_shortcut_families ignores NULL sequence on non-fixed-seq families",
    {
        pvals <- matrix(
            c(0.001, 0.01, 0.001, 0.5, 0.001, 0.001),
            nrow = 2,
            byrow = TRUE
        )
        fam_index <- c(0L, 1L, 1L)
        test <- c(0L, 3L)
        w <- c(0.5, 0.5)
        G <- matrix(c(0, 1, 1, 0), nrow = 2)

        ref <- graph_shortcut_families(
            pvals,
            fam_index,
            test,
            list(0L, c(2L, 1L)),
            0.025,
            w,
            G
        )
        expect_identical(
            graph_shortcut_families(
                pvals,
                fam_index,
                test,
                list(NULL, c(2L, 1L)),
                0.025,
                w,
                G
            ),
            ref
        )
        expect_identical(
            graph_shortcut_families_parallel(
                pvals,
                fam_index,
                test,
                list(NULL, c(2L, 1L)),
                0.025,
                w,
                G,
                num_threads = 2L
            ),
            ref
        )
    }
)

### WITHIN-FAMILY ADJUSTMENT ###

test_that("adjust_pvals_families equals stats::p.adjust (k = 1..4)", {
    withr::local_seed(1)

    for (test in c("hommel", "hochberg", "holm")) {
        for (k in 1:4) {
            pvals <- matrix(stats::runif(2000 * k)^2, ncol = k)
            expected <- t(apply(pvals, 1, stats::p.adjust, method = test))
            if (k == 1) {
                expected <- t(expected)
            }

            expect_identical(
                adjust_families_r(pvals, list(seq_len(k)), test),
                unname(expected),
                info = paste(test, "k =", k)
            )
        }
    }
})

test_that("adjust_pvals_families adjusts each family on its own", {
    withr::local_seed(2)
    pvals <- matrix(stats::runif(500 * 4)^2, ncol = 4)
    members <- list(c(1, 3), 4, 2)
    test <- c("holm", "hommel", "hochberg")

    expected <- pvals
    for (f in seq_along(members)) {
        idx <- members[[f]]
        expected[, idx] <- t(apply(
            pvals[, idx, drop = FALSE],
            1,
            stats::p.adjust,
            method = test[f]
        ))
    }

    expect_identical(adjust_families_r(pvals, members, test), expected)
})

### OUTPUTS ###

test_that("graph_shortcut_families returns a LogicalMatrix with correct dims", {
    out <- graph_shortcut_families(
        pvals_fixture[1:10, 1:4],
        family = c(0L, 1L, 1L, 2L),
        test = c(0L, 0L, 0L),
        sequence = list(integer(0), integer(0), integer(0)),
        alpha = 0.025,
        w = c(1, 0, 0),
        G = matrix(c(0, 0, 1, 1, 0, 0, 0, 1, 0), nrow = 3)
    )
    expect_true(is.matrix(out))
    expect_type(out, "logical")
    expect_identical(dim(out), c(10L, 4L))
})

### EQUIVALENCE ###

test_that("all-singleton families are identical to graph_shortcut", {
    for (m in 2:4) {
        gr <- make_test_graph(m, seed = 300 + m)
        pvals <- pvals_fixture[1:5000, seq_len(m)]
        test_m <- rep(0L, m)
        seq_m <- replicate(m, integer(0), simplify = FALSE)

        expect_identical(
            graph_shortcut_families(
                pvals,
                0:(m - 1),
                test_m,
                seq_m,
                0.025,
                gr$w,
                gr$G
            ),
            graph_shortcut(pvals, 0.025, gr$w, gr$G),
            info = paste("m =", m)
        )
    }
})

test_that(
    "all-singleton fixed-sequence families are identical to graph_shortcut",
    {
        for (m in 2:4) {
            gr <- make_test_graph(m, seed = 400 + m)
            pvals <- pvals_fixture[1:5000, seq_len(m)]
            test_m <- rep(3L, m)
            seq_m <- as.list(0:(m - 1))

            expect_identical(
                graph_shortcut_families(
                    pvals,
                    0:(m - 1),
                    test_m,
                    seq_m,
                    0.025,
                    gr$w,
                    gr$G
                ),
                graph_shortcut(pvals, 0.025, gr$w, gr$G),
                info = paste("m =", m)
            )
        }
    }
)

test_that("graph_shortcut_families matches literal Algorithm 5.7", {
    withr::local_seed(57)

    for (test in c("hommel", "hochberg", "holm", "fixed-sequence")) {
        for (case in 1:10) {
            m <- sample(2:4, 1)
            num_fam <- sample.int(m, 1)
            members <- random_partition(m, num_fam)
            sequence <- random_sequence(members)
            gr <- random_family_graph(num_fam, full_rows = case %% 2 == 0)
            pvals <- matrix(stats::runif(300 * m)^4, ncol = m)

            out <- shortcut_families_r(
                pvals,
                members,
                test,
                gr$w,
                gr$G,
                sequence = sequence
            )
            for (order in c("lowest", "random")) {
                oracle <- alg57_oracle(
                    pvals,
                    members,
                    test,
                    gr$w,
                    gr$G,
                    order = order,
                    sequence = sequence
                )
                expect_identical(
                    unname(out),
                    oracle,
                    info = paste(test, "case", case, order)
                )
            }
        }
    }
})

test_that("worked example (families design, section 1.4)", {
    # Peanut primary; peanut secondaries; cashew, milk, egg primaries; egg,
    # milk and cashew secondaries. Hommel in every family.
    members <- list(1, 2:5, 6:8, 9:12, 13:16, 17:20)
    pvals <- matrix(
        c(
            0.004,
            0.003, 0.006, 0.015, 0.20,
            0.002, 0.009, 0.016,
            0.001, 0.002, 0.003, 0.004,
            0.004, 0.03, 0.5, 0.6,
            0.002, 0.003, 0.010, 0.012
        ),
        nrow = 1
    )
    w <- c(1, 0, 0, 0, 0, 0)
    G <- matrix(0, 6, 6)
    G[1, 2:3] <- c(0.25, 0.75)
    G[2, 3] <- 1
    G[3, 4:6] <- 1 / 3
    G[4, c(2, 5, 6)] <- c(0.001, 0.4995, 0.4995)
    G[5, c(4, 6)] <- 0.5
    G[6, c(4, 5)] <- 0.5

    out <- shortcut_families_r(pvals, members, "hommel", w, G)

    expect_identical(which(out), c(1L, 6:12, 17L, 18L))
    expect_identical(
        unname(out),
        alg57_oracle(pvals, members, "hommel", w, G, order = "random")
    )
})

### CASE CHECK ###

test_that("a family passes its weight on only when all members are rejected", {
    # Family 2 = {H2, H3} receives alpha from H1; H4 only from family 2.
    members <- list(1, 2:3, 4)
    w <- c(1, 0, 0)
    G <- matrix(
        c(
            0, 1, 0,
            0, 0, 1,
            1, 0, 0
        ),
        nrow = 3,
        byrow = TRUE
    )
    pvals <- rbind(
        c(0.001, 0.001, 0.010, 0.001), # family 2 emptied -> H4 rejected
        c(0.001, 0.001, 0.030, 0.001), # H2 only -> nothing reaches H4
        c(0.030, 0.001, 0.001, 0.001) # H1 fails -> nothing downstream
    )

    out <- shortcut_families_r(pvals, members, "hommel", w, G)

    expected <- rbind(
        c(TRUE, TRUE, TRUE, TRUE),
        c(TRUE, TRUE, FALSE, FALSE),
        c(FALSE, FALSE, FALSE, FALSE)
    )
    expect_identical(unname(out), expected)
})

test_that("a family that is never reached rejects nothing", {
    members <- list(1:2, 3, 4)
    w <- c(1, 0, 0)
    G <- matrix(
        c(
            0, 1, 0,
            1, 0, 0,
            1, 0, 0
        ),
        nrow = 3,
        byrow = TRUE
    )
    pvals <- matrix(1e-10, nrow = 5, ncol = 4)

    out <- shortcut_families_r(pvals, members, "hommel", w, G)

    expect_true(all(out[, 1:3]))
    expect_false(any(out[, 4]))
})

test_that("rows of G summing below 1 match the oracle", {
    withr::local_seed(11)
    members <- list(c(1, 4), 2, 3)
    w <- c(0.6, 0.4, 0)
    G <- matrix(
        c(
            0, 0.3, 0.2,
            0.1, 0, 0.5,
            0.4, 0.4, 0
        ),
        nrow = 3,
        byrow = TRUE
    )
    pvals <- matrix(stats::runif(2000 * 4)^4, ncol = 4)

    expect_identical(
        unname(shortcut_families_r(pvals, members, "holm", w, G)),
        alg57_oracle(pvals, members, "holm", w, G)
    )
})

test_that("graph_shortcut_families uses strict `<` at the family level", {
    # Family {H1, H2} with Holm: q = 2 * 0.0125 = 0.025 = w * alpha.
    pvals <- matrix(c(0.0125, 0.0125), nrow = 1)
    padj <- adjust_families_r(pvals, list(1:2), "holm")
    expect_identical(padj, matrix(c(0.025, 0.025), nrow = 1))

    out <- graph_shortcut_families(
        padj, c(0L, 0L), 0L, list(integer(0)), 0.025, 1, matrix(0)
    )
    expect_false(any(out))
})

test_that("fixed-sequence diverges from Holm since it is not adjusted", {
    # Same raw p-values as the Holm boundary case above, but fixed-sequence
    # compares them directly: 0.0125 < 0.025 for both, so both are rejected
    # (unlike Holm, which adjusts both to exactly 0.025 and rejects neither).
    pvals <- matrix(c(0.0125, 0.0125), nrow = 1)
    out <- shortcut_families_r(pvals, list(1:2), "fixed-sequence", 1, matrix(0))
    expect_true(all(out))
})

test_that("fixed-sequence also uses strict `<` at the boundary", {
    # Raw p exactly equal to the local level must not reject.
    pvals <- matrix(c(0.025, 0.025), nrow = 1)
    out <- shortcut_families_r(pvals, list(1:2), "fixed-sequence", 1, matrix(0))
    expect_false(any(out))
})

test_that("fixed-sequence stops at the first failure, in declared order", {
    # Declared order is H3, H1, H2. H3 (1st in sequence) passes, H1 (2nd)
    # fails, so H2 (3rd) is never reached even though its raw p would pass
    # on its own.
    pvals <- matrix(c(0.5, 0.001, 0.001), nrow = 1)
    out <- shortcut_families_r(
        pvals,
        list(1:3),
        "fixed-sequence",
        1,
        matrix(0),
        sequence = list(c(3, 1, 2))
    )
    expect_identical(unname(out), matrix(c(FALSE, FALSE, TRUE), nrow = 1))
})

test_that("fixed-sequence empties the family only when every member passes", {
    members <- list(1:3)
    w <- 1
    G <- matrix(0)
    sequence <- list(c(2, 1, 3))

    # All pass, in declared order
    out_pass <- shortcut_families_r(
        matrix(c(0.001, 0.001, 0.001), nrow = 1),
        members,
        "fixed-sequence",
        w,
        G,
        sequence = sequence
    )
    expect_true(all(out_pass))

    # Middle-of-sequence failure (H1, 2nd in sequence) blocks the rest, even
    # though the last declared member (H3) has a tiny p-value on its own.
    out_fail <- shortcut_families_r(
        matrix(c(0.5, 0.001, 0.001), nrow = 1),
        members,
        "fixed-sequence",
        w,
        G,
        sequence = sequence
    )
    expect_identical(unname(out_fail), matrix(c(FALSE, TRUE, FALSE), nrow = 1))
})

test_that(
    "alpha-recycling raises a fixed-sequence family's level mid-algorithm",
    {
    # Family 1 (Hommel) empties first and recycles all its weight to family 2
    # (fixed-sequence). H2's raw p is below the post-recycling level but at or
    # above the initial (near-zero) level of family 2.
    members <- list(1, 2:3)
    test <- c("hommel", "fixed-sequence")
    w <- c(1, 0)
    G <- matrix(c(0, 1, 0, 0), nrow = 2, byrow = TRUE)
    sequence <- list(1, c(2, 3))
    pvals <- matrix(c(0.001, 0.015, 0.001), nrow = 1)

    out <- shortcut_families_r(
        pvals, members, test, w, G, sequence = sequence
    )
    expect_identical(unname(out), matrix(c(TRUE, TRUE, TRUE), nrow = 1))
    for (order in c("lowest", "random")) {
        expect_identical(
            unname(out),
            alg57_oracle(
                pvals, members, test, w, G, order = order, sequence = sequence
            ),
            info = order
        )
    }

    # Same setup, but H3 fails even at the recycled level: only H2 is
    # rejected and family 2 is not emptied.
    pvals2 <- matrix(c(0.001, 0.015, 0.5), nrow = 1)
    out2 <- shortcut_families_r(
        pvals2, members, test, w, G, sequence = sequence
    )
    expect_identical(unname(out2), matrix(c(TRUE, TRUE, FALSE), nrow = 1))
})

test_that("alpha recycles between a Holm family and a fixed-sequence family", {
    # A primary singleton holds all alpha; on rejection it splits equally to
    # family 2 (Holm, H2-H3) and family 3 (fixed-sequence, H4-H5), which fully
    # recycle any freed weight to each other.
    members <- list(1, 2:3, 4:5)
    test <- c("hommel", "holm", "fixed-sequence")
    sequence <- list(1, 2:3, 4:5)
    w <- c(1, 0, 0)
    G <- matrix(c(
        0, 0.5, 0.5,
        0, 0,   1,
        0, 1,   0
    ), nrow = 3, byrow = TRUE)

    # Family 2 empties at the post-primary-recycle level (0.0125), passing
    # its whole level on to family 3 and raising it from 0.0125 to 0.025 --
    # enough for both fixed-sequence members to clear in declared order.
    pvals <- matrix(c(0.001, 0.005, 0.006, 0.02, 0.015), nrow = 1)
    out <- shortcut_families_r(pvals, members, test, w, G, sequence = sequence)
    expect_identical(unname(out), matrix(TRUE, nrow = 1, ncol = 5))
    for (order in c("lowest", "random")) {
        expect_identical(
            unname(out),
            alg57_oracle(
                pvals, members, test, w, G, order = order, sequence = sequence
            ),
            info = order
        )
    }

    # Family 2's members now fail Holm at 0.0125, so it never empties and
    # never recycles into family 3, which stays stuck below H4's raw p.
    pvals2 <- matrix(c(0.001, 0.3, 0.4, 0.02, 0.015), nrow = 1)
    out2 <- shortcut_families_r(
        pvals2,
        members,
        test,
        w,
        G,
        sequence = sequence
    )
    expect_identical(
        unname(out2),
        matrix(c(TRUE, FALSE, FALSE, FALSE, FALSE), nrow = 1)
    )
    for (order in c("lowest", "random")) {
        expect_identical(
            unname(out2),
            alg57_oracle(
                pvals2, members, test, w, G, order = order, sequence = sequence
            ),
            info = order
        )
    }
})

test_that("fixed-sequence does not use the flat independent read-out rule", {
    # Regression guard: the old (wrong) rule `p[j] < a[f]` independently per
    # hypothesis would reject H3 (3rd in sequence) despite H1 (1st) failing.
    pvals <- matrix(c(0.5, 0.001, 0.001), nrow = 1)
    out <- shortcut_families_r(
        pvals,
        list(1:3),
        "fixed-sequence",
        1,
        matrix(0),
        sequence = list(c(1, 2, 3))
    )
    expect_identical(unname(out), matrix(c(FALSE, FALSE, FALSE), nrow = 1))
})

test_that("read-only inputs are not mutated", {
    pvals <- pvals_fixture[1:500, 1:4]
    fam_index <- c(0L, 1L, 1L, 2L)
    test <- c(0L, 0L, 3L) # family 3 is fixed-sequence
    sequence <- list(integer(0), integer(0), 3L)
    w <- c(0.5, 0.5, 0)
    G <- matrix(
        c(
            0, 0.5, 0.5,
            0.5, 0, 0.5,
            0.5, 0.5, 0
        ),
        nrow = 3,
        byrow = TRUE
    )

    p_before <- pvals
    family_before <- fam_index
    test_before <- test
    sequence_before <- sequence
    w_before <- w
    G_before <- G

    padj <- adjust_pvals_families(pvals, fam_index, test = c(0L, 0L, 0L))
    padj_before <- padj
    invisible(
        graph_shortcut_families(
            padj,
            fam_index,
            test,
            sequence,
            0.025,
            w,
            G
        )
    )
    invisible(
        graph_shortcut_families_parallel(
            padj,
            fam_index,
            test,
            sequence,
            0.025,
            w,
            G,
            num_threads = 2
        )
    )

    expect_identical(pvals, p_before)
    expect_identical(padj, padj_before)
    expect_identical(fam_index, family_before)
    expect_identical(test, test_before)
    expect_identical(sequence, sequence_before)
    expect_identical(w, w_before)
    expect_identical(G, G_before)
})

### SERIAL equivalent to PARALLEL ###

test_that("graph_shortcut_families_parallel equals the serial kernel", {
    withr::local_seed(21)
    members <- list(c(1, 3), 2, 4)
    test <- c("hommel", "holm", "fixed-sequence")
    sequence <- list(c(1, 3), 2, 4)
    gr <- random_family_graph(3)
    pvals <- pvals_fixture[1:1e4, 1:4]
    padj <- .prepare_pvals(pvals, family_spec(members, test = test))
    fam_index <- family_index0(members)
    test_code_vec <- test_code(test)
    sequence0 <- family_sequence0(sequence)

    out_ref <- graph_shortcut_families(
        padj, fam_index, test_code_vec, sequence0, 0.025, gr$w, gr$G
    )

    for (nt in c(1L, 2L, 4L)) {
        expect_identical(
            graph_shortcut_families_parallel(
                padj,
                fam_index,
                test_code_vec,
                sequence0,
                0.025,
                gr$w,
                gr$G,
                num_threads = nt
            ),
            out_ref,
            info = paste("num_threads =", nt)
        )
    }
    for (gs in c(1L, 500L, 10000L)) {
        expect_identical(
            graph_shortcut_families_parallel(
                padj,
                fam_index,
                test_code_vec,
                sequence0,
                0.025,
                gr$w,
                gr$G,
                num_threads = 2,
                grain_size = gs
            ),
            out_ref,
            info = paste("grain_size =", gs)
        )
    }
})

test_that(
    "parallel kernel handles multi-member non-emptied fixed-sequence families",
    {
        withr::local_seed(42)
        members <- list(c(3, 1, 2), c(6, 4, 5), c(8, 7))
        test <- c("fixed-sequence", "hommel", "fixed-sequence")
        fs <- family_spec(members, test = test)
        gr <- random_family_graph(3)
        pvals <- matrix(stats::rbeta(5000 * 8, 0.4, 1), nrow = 5000, ncol = 8)
        padj <- .prepare_pvals(pvals, fs)
        fam_index <- family_spec_get_index(fs) - 1L
        test_code_vec <- family_spec_get_test(fs)
        sequence0 <- family_spec_get_sequence(fs)

        out_ref <- graph_shortcut_families(
            padj,
            fam_index,
            test_code_vec,
            sequence0,
            0.05,
            gr$w,
            gr$G
        )

        # Verify partial rejections actually occur in the fixed-sequence
        # families (exercising step 3b of shortcut_families_trial)
        fam1_sum <- rowSums(out_ref[, c(3, 1, 2)])
        fam3_sum <- rowSums(out_ref[, c(8, 7)])
        expect_true(any(fam1_sum > 0L & fam1_sum < 3L))
        expect_true(any(fam3_sum > 0L & fam3_sum < 2L))

        # Verify zero order violations in both fixed-sequence families
        expect_false(any(!out_ref[, 3] & (out_ref[, 1] | out_ref[, 2])))
        expect_false(any(!out_ref[, 1] & out_ref[, 2]))
        expect_false(any(!out_ref[, 8] & out_ref[, 7]))

        for (nt in c(1L, 2L, 4L)) {
            for (gs in c(-1L, 1L, 17L, 5000L)) {
                expect_identical(
                    graph_shortcut_families_parallel(
                        padj,
                        fam_index,
                        test_code_vec,
                        sequence0,
                        0.05,
                        gr$w,
                        gr$G,
                        num_threads = nt,
                        grain_size = gs
                    ),
                    out_ref,
                    info = paste("nt =", nt, "gs =", gs)
                )
            }
        }
    }
)

test_that(
    "mixed fixed-sequence and other-method families don't cross-contaminate",
    {
        withr::local_seed(99)
        members <- list(1:2, 3:4)
        test <- c("holm", "fixed-sequence")
        sequence <- list(1:2, c(4, 3))
        w <- c(0.5, 0.5)
        G <- matrix(c(0, 0.5, 0.5, 0), nrow = 2, byrow = TRUE)
        pvals <- matrix(stats::runif(500 * 4)^4, ncol = 4)

        out <- shortcut_families_r(
            pvals,
            members,
            test,
            w,
            G,
            sequence = sequence
        )
        for (order in c("lowest", "random")) {
            expect_identical(
                unname(out),
                alg57_oracle(
                    pvals,
                    members,
                    test,
                    w,
                    G,
                    order = order,
                    sequence = sequence
                ),
                info = order
            )
        }
    }
)
