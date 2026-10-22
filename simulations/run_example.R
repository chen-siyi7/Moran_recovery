source("R/setup.R")

simulate_recovery <- function(n = 200L, seed = 271828L, N = 20L, D = 8L,
                              times = c(4, 8), target_start = 0.7,
                              target_time = 6) {
    stopifnot(n >= 2L, N >= 5L, D >= 1L, length(times) == 2L,
              times[1] > 0, times[2] > times[1])
    starts <- c(0.2, 0.4, 0.6, 0.8)
    grid <- expand.grid(gamma = seq(-0.3, 0.3, 0.15),
                        slope = seq(-2.4, 0, 0.6))
    grid$logr <- 0
    grid$beta0 <- grid$gamma - 0.5 * grid$slope
    banks <- lapply(starts, function(start) {
        vapply(seq_len(nrow(grid)), function(i) {
            beta <- c(grid$beta0[i], grid$slope[i])
            probability <- design_joint(N, round(N * start), beta, times, D)
            log(pmax(as.vector(probability), 1e-300))
        }, numeric((D + 1L)^2))
    })
    equilibrium_bank <- vapply(seq_len(nrow(grid)), function(i) {
        beta <- c(grid$beta0[i], grid$slope[i])
        probability <- design_joint(N, round(N * 0.5), beta, times, D)
        log(pmax(as.vector(probability), 1e-300))
    }, numeric((D + 1L)^2))
    prediction <- vapply(seq_len(nrow(grid)), function(i) {
        transition <- kernel(N, c(grid$beta0[i], grid$slope[i]), target_time)
        sum(transition[round(N * target_start) + 1L, ] * (0:N)/N)
    }, numeric(1))
    beta <- c(0.6, -1.2)
    transition <- kernel(N, beta, target_time)
    truth <- sum(transition[round(N * target_start) + 1L, ] * (0:N)/N)
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    observations <- list(
        varied = draw(list(N = N, D = D, f = starts), beta, n, times),
        equilibrium = draw(list(N = N, D = D, f = rep(0.5, 4)), beta, n, times)
    )
    fitted <- list(
        varied = fit_prediction(observations$varied, rep(0, n), grid,
                                banks, prediction, calibration = "known"),
        equilibrium = fit_prediction(observations$equilibrium, rep(0, n), grid,
                                     rep(list(equilibrium_bank), 4L), prediction,
                                     calibration = "known")
    )
    summary <- do.call(rbind, lapply(names(fitted), function(layout) {
        fit <- fitted[[layout]]
        covered <- fit$lower <= truth & fit$upper >= truth
        interval <- wilson(sum(covered), n)
        data.frame(layout = layout, n = n, cultures = 4L, cells = 4L * N,
                   reads = 8L * D, truth = truth,
                   rmse = sqrt(mean((fit$estimate - truth)^2)),
                   median_width = median(fit$upper - fit$lower),
                   coverage = mean(covered), coverage_lower = interval[1],
                   coverage_upper = interval[2], row.names = NULL)
    }))
    list(seed = seed, N = N, D = D, times = times, grid = grid,
         target_start = target_start, target_time = target_time,
         observations = observations, fits = fitted, summary = summary)
}

result <- simulate_recovery()
save_result(result, "example_recovery")
write.csv(result$summary, "results/example_recovery_summary.csv", row.names = FALSE)
print(result$summary, row.names = FALSE)
