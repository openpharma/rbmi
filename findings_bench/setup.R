suppressMessages({
    pkgload::load_all("/workspace/Work/rbmi", quiet = TRUE)
    library(dplyr)
})

make_data <- function(n = 250, seed = 122) {
    set.seed(seed)
    time <- c(0, 2, 4, 6, 8, 10, 12)
    muC <- c(50.0, 51.66667, 53.33333, 55.0, 56.66667, 58.33333, 60.0)
    muT <- c(50.0, 51.66667, 53.33333, 54.16667, 55.0, 55.83333, 56.66667)
    covRE <- rbind(c(25.0, 6.25), c(6.25, 25.0))
    Sigma <- cbind(1, time / 12) %*% covRE %*% rbind(1, time / 12) + diag(2.5^2, nrow = length(time))
    parsC <- set_simul_pars(mu = muC, sigma = Sigma, n = n, prob_ice1 = 0.03,
        or_outcome_ice1 = 1.1, prob_post_ice1_dropout = 0.5, prob_miss = 0.05)
    parsT <- parsC
    parsT$mu <- muT
    parsT$prob_ice1 <- 0.04
    data <- simulate_data(parsC, parsT, post_ice1_traj = "CIR")
    data$sex <- factor(ifelse(as.integer(data$id) %% 2 == 0, "M", "F"))
    data$region <- factor(c("EU", "US", "ASIA")[as.integer(data$id) %% 3 + 1])
    data$age <- 40 + (as.integer(data$id) %% 30)
    data <- data[data$visit != "0", ]
    data$visit <- factor(as.character(data$visit), levels = as.character(1:6))
    data <- data[order(data$id, data$visit), ]

    data_ice <- data %>%
        arrange(id, visit) %>%
        filter(ind_ice1 == 1) %>%
        group_by(id) %>%
        slice(1) %>%
        ungroup() %>%
        select(id, visit) %>%
        mutate(strategy = "JR") %>%
        as.data.frame()
    # Remove post-ICE data
    data$outcome[data$ind_ice1 == 1] <- NA
    list(data = data, data_ice = data_ice)
}

vars <- set_vars(
    subjid = "id", visit = "visit", outcome = "outcome", group = "group",
    covariates = c("outcome_bl*visit", "group*visit", "sex", "region", "age"),
    strategy = "strategy"
)
vars_an <- vars
vars_an$covariates <- c("outcome_bl", "sex", "region", "age")

tm <- function(expr) {
    t <- system.time(expr)[["elapsed"]]
    t
}
