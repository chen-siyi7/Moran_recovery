source("R/setup.R")
source("R/design_information.R")
source("R/design_performance.R")
od <- "results"
base <- readRDS("results/recovery_prediction.rds")
plan <- base$plan
plan$seed <- 21102027L
plan$copies <- 48L
plan$slopes <- -1.2
plan$central_gamma_step <- 0.00625
bank <- readRDS("cache/recovery_prediction_bank_fine.rds")
extra_gamma <- seq(-0.15, 0.15, 0.00625)
extra_gamma <- extra_gamma[abs(extra_gamma/0.025 - round(extra_gamma/0.025)) > 1e-07]
extra_grid <- expand.grid(gamma = extra_gamma, slope = plan$fitted_slopes, logr = plan$log_turnover)
extra_grid$beta0 <- extra_grid$gamma - 0.5 * extra_grid$slope
cache <- "cache/recovery_additional_budget_bank.rds"
if (file.exists(cache)) {
    extra <- readRDS(cache)
    stopifnot(identical(extra$grid, extra_grid))
} else {
    E <- vapply(0:plan$D, function(y) dbinom(y, plan$D, (0:plan$N)/(2 * plan$N)), numeric(plan$N +
        1))
    bb <- lapply(plan$starts, function(f) matrix(0, (plan$D + 1)^2, nrow(extra_grid)))
    pp <- numeric(nrow(extra_grid))
    mass <- 0
    for (i in seq_len(nrow(extra_grid))) {
        K <- kernel(plan$N, c(extra_grid$beta0[i], extra_grid$slope[i]), 4, exp(extra_grid$logr[i]))
        KE <- K %*% E
        for (j in seq_along(plan$starts)) {
            P <- crossprod(E, K[round(plan$N * plan$starts[j]) + 1, ] * KE)
            mass <- max(mass, abs(sum(P) - 1))
            bb[[j]][, i] <- log(pmax(as.vector(P), 1e-300))
        }
        pp[i] <- sum(K[49, ] * (0:plan$N)/plan$N)
        if (i%%2000 == 0)
            cat("Additional recovery bank", i, "/", nrow(extra_grid), "\n")
    }
    stopifnot(mass < 1e-08)
    extra <- list(grid = extra_grid, banks = bb, prediction = pp, mass_error = mass)
    saveRDS(extra, cache, compress = FALSE)
}

grid <- rbind(bank$grid, extra$grid)
pred <- c(bank$prediction, extra$prediction)
banks <- lapply(1:4, function(j) cbind(bank$banks[[j]], extra$banks[[j]]))
rm(bank, extra)
gc()
known <- which(abs(grid$logr) < 1e-08)
edge <- abs(grid$gamma) == max(abs(grid$gamma)) | grid$slope %in% range(grid$slope)
edge_unknown <- edge | abs(grid$logr) == max(abs(grid$logr))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(plan$seed)
obs <- draw(list(N = plan$N, D = plan$D, f = rep(plan$starts, plan$copies)), c(0.6, -1.2),
    plan$n)
z <- rnorm(plan$n, 0, plan$pilot_log_sd)
fit <- fit_prediction(obs, z, grid = grid, banks = banks, pred = pred, calibration = plan$calibration,
    pilot_log_sd = plan$pilot_log_sd)
mu <- unique(base$summary$truth[base$summary$slope == -1.2])
stopifnot(length(mu) == 1)
rows <- lapply(plan$calibration, function(case) {
    f <- fit[fit$calibration == case, ]
    err <- f$estimate - mu
    cover <- f$lower <= mu + 1e-10 & f$upper >= mu - 1e-10
    ci <- wilson(sum(cover), nrow(f))
    data.frame(slope = -1.2, copies = 48, cultures = 192, initial_cells = 15360, reads = 15360,
        calibration = case, n = nrow(f), truth = mu, bias = mean(err), rmse = sqrt(mean(err^2)),
        rmse_se = sd(err^2)/sqrt(nrow(f))/(2 * sqrt(mean(err^2))), median_width = median(f$upper -
            f$lower), coverage = mean(cover), coverage_lower = ci[1], coverage_upper = ci[2],
        region_edge = mean(f$region_edge), rmse_target_met = sqrt(mean(err^2)) <= 0.01, width_target_met = median(f$upper -
            f$lower) <= 0.04, fraction_absolute_error_target = mean(abs(err) <= 0.01))
})

summary <- do.call(rbind, rows)
save_result(list(plan = plan, summary = summary), "recovery_budget")
saveRDS(list(plan = plan, observations = obs, pilot = z, fit = fit), "results/recovery_budget_draws.rds",
    compress = "xz")
write.csv(summary, "results/recovery_budget_summary.csv", row.names = FALSE)
print(summary)
