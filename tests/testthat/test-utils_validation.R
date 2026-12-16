test_that("vec_values_to_string", {
    expect_identical(
        vec_values_to_string(1:5),
        "[1, 2, 3, 4, 5]"
    )

    expect_identical(
        vec_values_to_string(c(0.0000434, 0.4323728328, 0.547583953)),
        "[0.00..., 0.43..., 0.54...]"
    )
})
