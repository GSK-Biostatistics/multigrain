# derive_check_from_quo -------------------------------------------------

test_that("derive_check_from_quo strips the `check_` prefix", {
    call <- rlang::quo(validate_vec_complete(x))

    expect_identical(
        derive_check_from_quo(call),
        "validate_complete"
    )
})

test_that("derive_check_from_quo leaves the name untouched", {
    # when there's no `check_` prefix
    call <- rlang::quo(some_other_fn(x))

    expect_identical(
        derive_check_from_quo(call),
        "some_other_fn"
    )
})


# expect_validation_status ------------------------------------------------

# a minimal stand-in for a `check_vec_*()` function, so these tests don't
# depend on any specific validator
validate_vec_dummy <- function(passed) {
    validation_status(
        check = "validate_dummy",
        passed = passed,
        message = if (passed) "it passed" else "it failed"
    )
}

test_that("expect_validation_status derives `check` when not supplied", {
    expect_validation_status(
        validate_vec_dummy(TRUE),
        status = TRUE
    )
})

test_that("expect_validation_status accepts an explicit `check`", {
    expect_validation_status(
        validate_vec_dummy(FALSE),
        status = FALSE,
        check = "validate_dummy"
    )
})

test_that("expect_validation_status complains", {
    # when `check` doesn't match
    expect_error(
        expect_validation_status(
            validate_vec_dummy(TRUE),
            status = TRUE,
            check = "not_the_right_check"
        )
    )

    # when `passed` doesn't match `status`
    expect_error(
        expect_validation_status(
            validate_vec_dummy(TRUE),
            status = FALSE
        )
    )
})


# expect_validation_pass / expect_validation_fail -------------------------

test_that("expect_validation_pass works", {
    # expects a passing result
    expect_validation_pass(
        validate_vec_dummy(TRUE)
    )

    # fails on a failing result
    expect_error(
        expect_validation_pass(
            validate_vec_dummy(FALSE)
        )
    )
})

test_that("expect_validation_fail works", {
    # expects a failing result
    expect_validation_fail(
        validate_vec_dummy(FALSE)
    )

    # fails on a passing result
    expect_error(
        expect_validation_fail(
            validate_vec_dummy(TRUE)
        )
    )
})

test_that("expect_validation_pass & _fail forward an explicit `check`", {
    expect_validation_pass(
        validate_vec_dummy(TRUE),
        check = "validate_dummy"
    )

    expect_validation_fail(
        validate_vec_dummy(FALSE),
        check = "validate_dummy"
    )
})
