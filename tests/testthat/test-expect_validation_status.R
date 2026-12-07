# derive_check_from_call -------------------------------------------------

test_that("derive_check_from_call strips the `validate_` prefix", {
    call <- rlang::quo(validate_vec_complete(x))

    expect_identical(
        derive_check_from_call(call),
        "vec_complete"
    )
})

test_that("derive_check_from_call works with namespaced calls", {
    call <- rlang::quo(pkg::validate_vec_upper_bound(x))

    expect_identical(
        derive_check_from_call(call),
        "vec_upper_bound"
    )
})

test_that("derive_check_from_call leaves the name untouched when there's no `validate_` prefix", {
    call <- rlang::quo(some_other_fn(x))

    expect_identical(
        derive_check_from_call(call),
        "some_other_fn"
    )
})


# expect_validation_status ------------------------------------------------

# a minimal stand-in for a `validate_vec_*()` function, so these tests don't
# depend on any specific validator
validate_vec_dummy <- function(passed) {
    check_result_tibble(
        check = "vec_dummy",
        passed = passed,
        message = if (passed) "it passed" else "it failed"
    )
}

test_that("expect_validation_status derives `check` from the call when not supplied", {
    expect_validation_status(
        validate_vec_dummy(TRUE),
        status = TRUE
    )
})

test_that("expect_validation_status accepts an explicit `check`", {
    expect_validation_status(
        validate_vec_dummy(FALSE),
        status = FALSE,
        check = "vec_dummy"
    )
})

test_that("expect_validation_status fails when `check` doesn't match", {
    expect_error(
        expect_validation_status(
            validate_vec_dummy(TRUE),
            status = TRUE,
            check = "not_the_right_check"
        )
    )
})

test_that("expect_validation_status fails when `passed` doesn't match `status`", {
    expect_error(
        expect_validation_status(
            validate_vec_dummy(TRUE),
            status = FALSE
        )
    )
})

test_that("expect_validation_status fails when the expression isn't a tibble", {
    expect_error(
        expect_validation_status(
            list(check = "vec_dummy", passed = TRUE, message = "it passed"),
            status = TRUE
        )
    )
})


# expect_validation_pass / expect_validation_fail -------------------------

test_that("expect_validation_pass expects a passing result", {
    expect_validation_pass(
        validate_vec_dummy(TRUE)
    )
})

test_that("expect_validation_pass fails on a failing result", {
    expect_error(
        expect_validation_pass(
            validate_vec_dummy(FALSE)
        )
    )
})

test_that("expect_validation_fail expects a failing result", {
    expect_validation_fail(
        validate_vec_dummy(FALSE)
    )
})

test_that("expect_validation_fail fails on a passing result", {
    expect_error(
        expect_validation_fail(
            validate_vec_dummy(TRUE)
        )
    )
})

test_that("expect_validation_pass/fail forward an explicit `check`", {
    expect_validation_pass(
        validate_vec_dummy(TRUE),
        check = "vec_dummy"
    )

    expect_validation_fail(
        validate_vec_dummy(FALSE),
        check = "vec_dummy"
    )
})
