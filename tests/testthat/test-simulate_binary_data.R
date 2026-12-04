test_that("binary simulation thresholds the shared latent trajectories", {
    control_cor <- 0.5^abs(outer(0:3, 0:3, "-"))
    treatment_cor <- 0.25^abs(outer(0:3, 0:3, "-"))
    pars_c <- set_simul_pars(
        mu = c(0, -0.2, 0.2, 0.4),
        sigma = control_cor * outer(1:4, 1:4),
        n = 40,
        prob_ice2 = 0.25
    )
    pars_t <- set_simul_pars(
        mu = c(0, 0.3, 0.4, 0.5),
        sigma = treatment_cor * outer(2:5, 2:5),
        n = 50,
        prob_ice1 = c(0, 1, 0),
        or_outcome_ice1 = 1.5,
        prob_post_ice1_dropout = 0.35,
        prob_miss = 0.2
    )
    custom <- function(pars_group, pars_ref, index_mar) {
        pars_group$mu[!index_mar] <- 10
        pars_group
    }
    strategies <- getStrategies(custom = custom)
    set.seed(720)
    data <- simulate_binary_data(pars_c, pars_t, "custom", strategies)

    expect_identical(pars_c$sigma, control_cor * outer(1:4, 1:4))
    expect_identical(pars_t$sigma, treatment_cor * outer(2:5, 2:5))
    pars_c$sigma <- control_cor
    pars_t$sigma <- treatment_cor
    set.seed(720)
    latent <- simulate_data(pars_c, pars_t, "custom", strategies)
    outcomes <- c("outcome_bl", "outcome_noICE", "outcome")
    latent[outcomes] <- lapply(latent[outcomes], function(z) as.integer(z > 0))
    expect_identical(data, latent)

    set.seed(720)
    expect_identical(simulate_binary_data(pars_c, pars_t, "custom", strategies), data)
    expect_identical(levels(data$id), paste0("id_", seq_len(90)))
    expect_identical(levels(data$group), c("Control", "Intervention"))
    expect_identical(levels(data$visit), as.character(0:3))
    expect_equal(as.vector(table(data$group)), c(40, 50) * 4)
    expect_false(anyNA(data$outcome_noICE))

    baseline <- data$visit == "0"
    expect_identical(data$outcome[baseline], data$outcome_bl[baseline])
    expect_identical(data$outcome_bl, rep(data$outcome[baseline], each = 4))
    expect_false(anyNA(data$outcome[baseline]))

    adjusted <- data$group == "Intervention" & data$ind_ice1 == 1 & !is.na(data$outcome)
    expect_true(any(adjusted & data$outcome_noICE == 0))
    expect_true(all(data$outcome[adjusted] == 1L))
    expect_true(any(data$dropout_ice1 == 1))
    expect_true(any(data$ind_ice2 == 1))
    expect_true(all(is.na(data$outcome[data$dropout_ice1 == 1 | data$ind_ice2 == 1])))
    expect_true(any(is.na(data$outcome) & data$dropout_ice1 == 0 & data$ind_ice2 == 0))
})

test_that("binary and continuous simulations support a single follow-up", {
    pars_c <- set_simul_pars(c(-0.5, 0.5), diag(2), n = 3, prob_ice2 = 1)
    pars_t <- set_simul_pars(c(-0.5, 1), diag(2), n = 5, prob_ice1 = 1)
    set.seed(347)
    data <- simulate_binary_data(pars_c, pars_t, "CIR")
    expect_identical(levels(data$visit), c("0", "1"))
    expect_equal(nrow(data), 16)
    expect_identical(data$ind_ice1 == 1, data$group == "Intervention" & data$visit == "1")
    expect_identical(is.na(data$outcome), data$group == "Control" & data$visit == "1")

    set.seed(347)
    latent <- simulate_data(pars_c, pars_t, "CIR")
    expect_identical(data$outcome, as.integer(latent$outcome > 0))
    expect_equal(
        simulate_ice(
            outcome = c(-100, 0, 100, 0),
            visits = factor(c(0, 1, 0, 1)),
            ids = factor(c(1, 1, 2, 2)),
            prob_ice = 0.5,
            or_outcome_ice = 2,
            baseline_mean = 0
        ),
        c(0, 0, 0, 1)
    )
})

test_that("binary simulation has the specified no-ICE probit probabilities", {
    sigma <- 0.5^abs(outer(0:2, 0:2, "-")) * outer(2:4, 2:4)
    prob_c <- c(0.3, 0.42, 0.55)
    prob_t <- c(0.3, 0.57, 0.72)
    n <- 1500
    pars_c <- set_simul_pars(qnorm(prob_c), sigma, n)
    pars_t <- set_simul_pars(qnorm(prob_t), sigma, n)
    set.seed(611)
    data <- simulate_binary_data(pars_c, pars_t, "MAR")
    observed <- tapply(data$outcome, list(data$group, data$visit), mean)
    expected <- rbind(prob_c, prob_t)
    standard_error <- sqrt(expected * (1 - expected) / n)
    expect_true(all(abs(observed - expected) < 4 * standard_error))
    expect_identical(data$outcome, data$outcome_noICE)
})

test_that("binary simulation validates its latent inputs", {
    pars <- set_simul_pars(rep(0, 3), diag(3), n = 5)
    expect_error(simulate_binary_data(unclass(pars), pars, "MAR"), "pars_c.*simul_pars")

    invalid <- pars
    invalid$mu[2] <- Inf
    expect_error(simulate_binary_data(pars, invalid, "MAR"), "pars_t\\$mu.*finite")
    expect_error(
        simulate_binary_data(set_simul_pars(0, diag(1), n = 5), pars, "MAR"),
        "at least one follow-up"
    )
    expect_error(
        simulate_binary_data(set_simul_pars(c(0, 0), diag(2), n = 5), pars, "MAR"),
        "same number of visits"
    )

    invalid <- pars
    invalid$n <- 1.5
    expect_error(simulate_binary_data(pars, invalid, "MAR"), "positive integer")

    invalid <- pars
    invalid$sigma[1, 2] <- 0.5
    expect_error(simulate_binary_data(invalid, pars, "MAR"), "symmetric")
    invalid$sigma <- matrix(1, 3, 3)
    expect_error(simulate_binary_data(invalid, pars, "MAR"), "positive-definite")
    invalid$sigma <- diag(c(0, 1, 1))
    expect_error(simulate_binary_data(invalid, pars, "MAR"), "positive-definite")
    invalid$sigma <- diag(c(Inf, 1, 1))
    expect_error(simulate_binary_data(invalid, pars, "MAR"), "finite")
})
