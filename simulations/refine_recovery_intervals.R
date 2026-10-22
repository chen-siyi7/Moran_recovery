source("R/setup.R")
source("R/design_information.R")
source("R/design_performance.R")
od <- "results"
z <- readRDS("results/recovery_budget_draws.rds")
plan <- z$plan
g <- sort(unique(round(c(seq(-0.6, 0.6, 0.025), seq(-0.15, 0.15, 0.003125)), 8)))
b <- sort(unique(round(c(seq(-4.8, 1.2, 0.2), seq(-2, -0.4, 0.05)), 8)))
grid <- expand.grid(gamma = g, slope = b, logr = 0)
grid$beta0 <- grid$gamma - 0.5 * grid$slope
E <- vapply(0:40, function(y) dbinom(y, 40, (0:80)/160), numeric(81))
banks <- lapply(1:4, function(i) matrix(0, 1681, nrow(grid)))
pred <- numeric(nrow(grid))
for (i in seq_len(nrow(grid))) {
    K <- kernel(80, c(grid$beta0[i], grid$slope[i]), 4)
    KE <- K %*% E
    for (j in 1:4) {
        P <- crossprod(E, K[round(80 * plan$starts[j]) + 1, ] * KE)
        stopifnot(abs(sum(P) - 1) < 1e-08)
        banks[[j]][, i] <- log(pmax(as.vector(P), 1e-300))
    }
    pred[i] <- sum(K[49, ] * (0:80)/80)
    if (i%%1000 == 0)
        cat("Resolving known-turnover profile", i, "/", nrow(grid), "\n")
}

known <- seq_len(nrow(grid))
edge <- abs(grid$gamma) == max(abs(grid$gamma)) | grid$slope %in% range(grid$slope)
edge_unknown <- edge
plan$calibration <- "known"
f <- fit_prediction(z$observations, z$pilot, grid = grid, banks = banks, pred = pred, calibration = plan$calibration,
    pilot_log_sd = plan$pilot_log_sd)
old <- z$fit[z$fit$calibration == "known", ]
saveRDS(list(original = old, refined = f), "results/recovery_known_resolution_fits.rds")
z$fit[z$fit$calibration == "known", ] <- f
z$plan$known_turnover_gamma_step <- 0.003125
z$plan$known_turnover_central_slope_step <- 0.05
x <- readRDS("results/recovery_budget.rds")
mu <- x$summary$truth[1]
e <- f$estimate - mu
cv <- f$lower <= mu + 1e-10 & f$upper >= mu - 1e-10
ci <- wilson(sum(cv), nrow(f))
row <- x$summary[x$summary$calibration == "known", ]
row$bias <- mean(e)
row$rmse <- sqrt(mean(e^2))
row$rmse_se <- sd(e^2)/sqrt(nrow(f))/(2 * row$rmse)
row$median_width <- median(f$upper - f$lower)
row$coverage <- mean(cv)
row$coverage_lower <- ci[1]
row$coverage_upper <- ci[2]
row$region_edge <- mean(f$region_edge)
row$rmse_target_met <- row$rmse <= 0.01
row$width_target_met <- row$median_width <= 0.04
row$fraction_absolute_error_target <- mean(abs(e) <= 0.01)
x$summary[x$summary$calibration == "known", ] <- row
x$plan <- z$plan
save_result(x, "recovery_budget")
saveRDS(z, "results/recovery_budget_draws.rds", compress = "xz")
write.csv(x$summary, "results/recovery_budget_summary.csv", row.names = FALSE)
print(x$summary)
