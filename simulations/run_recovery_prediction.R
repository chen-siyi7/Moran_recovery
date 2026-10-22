source("R/setup.R")
source("R/design_information.R")
source("R/design_performance.R")
od <- "results"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
plan <- list(seed = 21102026L, N = 80L, D = 40L, times = c(4, 8), starts = c(0.2, 0.4, 0.6,
    0.8), copies = c(1L, 7L, 12L), n = 2000L, slopes = c(-0.6, -1.2, -2.4), gamma = seq(-0.6,
    0.6, 0.025), fitted_slopes = seq(-4.8, 1.2, 0.2), log_turnover = seq(-0.8, 0.8, 0.1), recovery_start = 0.6,
    recovery_time = 4, recovery_times = seq(0, 8, 0.25), calibration = c("known", "pilot",
        "none"), pilot_log_sd = 0.2, target = list(mean_recovery_rmse = 0.01, median_interval_width = 0.04))

grid <- expand.grid(gamma = plan$gamma, slope = plan$fitted_slopes, logr = plan$log_turnover)
grid$beta0 <- grid$gamma - 0.5 * grid$slope
N <- plan$N
D <- plan$D
E <- vapply(0:D, function(y) dbinom(y, D, (0:N)/(2 * N)), numeric(N + 1))
cache <- "cache/recovery_prediction_bank_fine.rds"
if (file.exists(cache)) {
    bank <- readRDS(cache)
    stopifnot(identical(bank$grid, grid))
    banks <- bank$banks
    pred <- bank$prediction
} else {
    banks <- lapply(plan$starts, function(f) matrix(0, (D + 1)^2, nrow(grid)))
    pred <- numeric(nrow(grid))
    mass_error <- 0
    for (g in seq_len(nrow(grid))) {
        K <- kernel(N, c(grid$beta0[g], grid$slope[g]), 4, exp(grid$logr[g]))
        KE <- K %*% E
        for (j in seq_along(plan$starts)) {
            P <- crossprod(E, K[round(N * plan$starts[j]) + 1, ] * KE)
            mass_error <- max(mass_error, abs(sum(P) - 1))
            banks[[j]][, g] <- log(pmax(as.vector(P), 1e-300))
        }
        pred[g] <- sum(K[round(N * plan$recovery_start) + 1, ] * (0:N)/N)
        if (g%%1519 == 0)
            cat("Recovery likelihood bank", g, "/", nrow(grid), "\n")
    }
    stopifnot(mass_error < 1e-08)
    bank <- list(grid = grid, banks = banks, prediction = pred, mass_error = mass_error)
    saveRDS(bank, cache, compress = FALSE)
}

stopifnot(all(pred >= 0 & pred <= 1))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(plan$seed)
draws <- list()
rows <- list()
truth <- list()
q <- 0
for (b in plan$slopes) {
    beta <- c(-0.5 * b, b)
    K <- kernel(N, beta, plan$recovery_time)
    mu <- sum(K[round(N * 0.6) + 1, ] * (0:N)/N)
    variance <- sum(K[round(N * 0.6) + 1, ] * ((0:N)/N - mu)^2)
    truth[[as.character(b)]] <- data.frame(slope = b, time = plan$recovery_times, mean = vapply(plan$recovery_times,
        function(t) sum(kernel(N, beta, t)[round(N * 0.6) + 1, ] * (0:N)/N), 0), endpoint = mu,
        individual_sd = sqrt(variance))
    for (copies in plan$copies) {
        design <- list(N = N, D = D, f = rep(plan$starts, copies))
        obs <- draw(design, beta, plan$n)
        z <- rnorm(plan$n, 0, plan$pilot_log_sd)
        fit <- fit_prediction(obs, z, grid = grid, banks = banks, pred = pred, calibration = plan$calibration,
            pilot_log_sd = plan$pilot_log_sd)
        for (case in plan$calibration) {
            f <- fit[fit$calibration == case, ]
            err <- f$estimate - mu
            cover <- f$lower <= mu + 1e-10 & f$upper >= mu - 1e-10
            ci <- wilson(sum(cover), nrow(f))
            rows[[length(rows) + 1]] <- data.frame(slope = b, copies = copies, cultures = 4 *
                copies, initial_cells = 320 * copies, reads = 320 * copies, calibration = case,
                n = nrow(f), truth = mu, bias = mean(err), rmse = sqrt(mean(err^2)), rmse_se = sd(err^2)/sqrt(nrow(f))/(2 *
                  sqrt(mean(err^2))), median_width = median(f$upper - f$lower), coverage = mean(cover),
                coverage_lower = ci[1], coverage_upper = ci[2], region_edge = mean(f$region_edge),
                rmse_target_met = sqrt(mean(err^2)) <= plan$target$mean_recovery_rmse, width_target_met = median(f$upper -
                  f$lower) <= plan$target$median_interval_width, fraction_absolute_error_target = mean(abs(err) <=
                  plan$target$mean_recovery_rmse))
        }
        q <- q + 1
        draws[[q]] <- list(slope = b, copies = copies, observations = obs, pilot = z, fit = fit)
        cat("Recovery evaluations: slope", b, "cultures", 4 * copies, "complete\n")
    }
}

summary <- do.call(rbind, rows)
truth <- do.call(rbind, truth)
write.csv(summary, "results/recovery_prediction_summary.csv", row.names = FALSE)
write.csv(truth, "results/recovery_prediction_truth.csv", row.names = FALSE)
saveRDS(list(plan = plan, evaluation = draws), "results/recovery_prediction_draws.rds", compress = "xz")
save_result(list(plan = plan, summary = summary, truth = truth), "recovery_prediction")
source("R/design_robustness.R")
local <- list()
for (b in plan$slopes) {
    beta <- c(-0.5 * b, b)
    des <- list(N = N, D = D, f = plan$starts)
    sc <- list(unknown_r = TRUE, unknown_f = FALSE, unknown_tau = FALSE, calibration_cells = 0,
        kappa = Inf, random_start = FALSE, tau = 0)
    F <- robust_information(des, beta, 8, sc)$fisher
    meanfun <- function(theta) sum(kernel(N, theta[1:2], 4, exp(theta[3]))[49, ] * (0:N)/N)
    theta <- c(beta, 0)
    h <- 5e-05
    gradient <- vapply(1:3, function(j) {
        a <- d <- theta
        a[j] <- a[j] + h
        d[j] <- d[j] - h
        (meanfun(a) - meanfun(d))/(2 * h)
    }, 0)
    for (copies in plan$copies) for (case in plan$calibration) {
        M <- copies * F
        if (case == "known") {
            M <- M[1:2, 1:2]
            g <- gradient[1:2]
        }
        else {
            g <- gradient
            if (case == "pilot")
                M[3, 3] <- M[3, 3] + 1/plan$pilot_log_sd^2
        }
        se <- sqrt(as.numeric(t(g) %*% solve(M, g)))
        local[[length(local) + 1]] <- data.frame(slope = b, copies = copies, calibration = case,
            se = se, local_scalar_width = 2 * qnorm(0.975) * se)
    }
}

local <- do.call(rbind, local)
write.csv(local, "results/recovery_prediction_local.csv", row.names = FALSE)
checks <- list(status = "passed", language = "R", new_experiments = plan$n * length(plan$copies) *
    length(plan$slopes), known_and_unknown_calibration_fit_to_same_draws = TRUE, turnover_pilot_independent = TRUE,
    parameter_count_known = 2L, parameter_count_unknown = 3L, probability_mass_error = bank$mass_error,
    predictions_in_unit_interval = all(pred >= 0 & pred <= 1))

print(summary)
