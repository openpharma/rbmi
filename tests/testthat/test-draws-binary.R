binary_trial <- function() {
    dat <- expand.grid(
        subjid = factor(letters[1:8]),
        visit = factor(c("early", "late"), levels = c("early", "late"))
    )
    dat$group <- factor(rep(rep(c("active", "control"), each = 4), 2))
    dat$outcome <- rep(0:1, 8)
    dat$status <- as.integer(dat$visit == "late" & dat$subjid == "a")
    dat
}

test_that("binary preparation aligns scheduled predictors and preserves retrieved outcomes", {
    dat <- binary_trial()
    ice <- data.frame(subjid = "a", visit = "late", strategy = "CIR")
    prepared <- prepare_binary_design(dat, ice, set_vars(covariates = "status"))
    row <- with(prepared$data$data, subjid == "a" & visit == "late")
    expect_equal(prepared$design[row, "status"], 1)
    expect_false(prepared$fit_mask[row])
    expect_false(prepared$data$is_missing$a[2])
    ice$strategy <- "MAR"
    expect_true(prepare_binary_design(dat, ice, set_vars())$fit_mask[row])
    dat$outcome[1] <- 2
    expect_error(prepare_binary_design(dat, NULL, set_vars()), "0, 1 or NA")
})
