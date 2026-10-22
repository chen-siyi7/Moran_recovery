source("R/setup.R")
source("R/design_information.R")
source("R/design_performance.R")
out_dir <- "results"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
plan <- list(seed = 21102028L, N = 80L, D = 40L, times = c(4, 8), mixed_starts = c(0.2, 0.4,
    0.6, 0.8), equilibrium_start = 0.5, held_start = 0.7, held_time = 6, measured_start = 0.6,
    measured_time = 4, copies = c(1L, 12L, 48L), n = 2000L, beta = c(0.6, -1.2), turnover = 1,
    calibration = "Known turnover in both layouts", predictors = c("Moran model", "Constant relative growth",
        "Unchanged composition", "Empirical interpolation"))

full <- readRDS("cache/recovery_prediction_bank_fine.rds")
columns <- which(abs(full$grid$logr) < 1e-10)
grid <- full$grid[columns, , drop = FALSE]
stopifnot(nrow(grid) == length(unique(grid$gamma)) * length(unique(grid$slope)), any(abs(grid$slope) <
    1e-10), all(abs(grid$logr) < 1e-10))
banks <- lapply(full$banks, function(b) b[, columns, drop = FALSE])
measured_mean <- full$prediction[columns]
rm(full)
gc()
cache <- "cache/recovery_transfer_bank.rds"
if (file.exists(cache)) {
    extension <- readRDS(cache)
    stopifnot(identical(extension$grid, grid))
} else {
    E <- vapply(0:plan$D, function(y) dbinom(y, plan$D, (0:plan$N)/(2 * plan$N)), numeric(plan$N +
        1))
    center_bank <- matrix(0, (plan$D + 1)^2, nrow(grid))
    held_mean <- numeric(nrow(grid))
    mass_error <- 0
    for (i in seq_len(nrow(grid))) {
        beta <- c(grid$beta0[i], grid$slope[i])
        K4 <- kernel(plan$N, beta, 4)
        P <- crossprod(E, K4[round(plan$N * plan$equilibrium_start) + 1, ] * (K4 %*% E))
        mass_error <- max(mass_error, abs(sum(P) - 1))
        center_bank[, i] <- log(pmax(as.vector(P), 1e-300))
        K6 <- kernel(plan$N, beta, plan$held_time)
        held_mean[i] <- sum(K6[round(plan$N * plan$held_start) + 1, ] * (0:plan$N)/plan$N)
        if (i%%250 == 0)
            cat("Held-target bank", i, "/", nrow(grid), "\n")
    }
    stopifnot(mass_error < 1e-08, all(held_mean >= 0), all(held_mean <= 1))
    extension <- list(grid = grid, center_bank = center_bank, held_mean = held_mean, mass_error = mass_error)
    saveRDS(extension, cache, compress = FALSE)
}

truth <- function(start, time) {
    K <- kernel(plan$N, plan$beta, time, plan$turnover)
    sum(K[round(plan$N * start) + 1, ] * (0:plan$N)/plan$N)
}

truth_held <- truth(plan$held_start, plan$held_time)
truth_measured <- truth(plan$measured_start, plan$measured_time)
reference_summary <- readRDS("results/recovery_prediction.rds")$summary
reference_truth <- unique(reference_summary$truth[reference_summary$slope == plan$beta[2]])
stopifnot(length(reference_truth) == 1L, abs(truth_measured - reference_truth) < 1e-10)
saved <- readRDS("results/recovery_prediction_draws.rds")$evaluation
budget <- readRDS("results/recovery_budget_draws.rds")
refined_measured <- budget$fit$estimate[budget$fit$calibration == "known"]
stopifnot(length(refined_measured) == plan$n)
mixed <- lapply(plan$copies, function(copies) {
    if (copies == 48L)
        return(budget$observations)
    z <- Filter(function(v) v$slope == plan$beta[2] && v$copies == copies, saved)
    stopifnot(length(z) == 1)
    z[[1]]$observations
})

rm(saved, budget)
gc()
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(plan$seed)
equilibrium_prob <- as.vector(design_joint(plan$N, round(plan$N * plan$equilibrium_start),
    plan$beta, plan$times, plan$D))
equilibrium <- lapply(plan$copies, function(copies) {
    matrix(sample.int(length(equilibrium_prob), plan$n * 4L * copies, replace = TRUE, prob = equilibrium_prob),
        nrow = plan$n, ncol = 4L * copies)
})

fit_on_grid <- function(obs, layout) {
    result <- matrix(NA_integer_, nrow(obs), 2, dimnames = list(NULL, c("moran", "constant")))
    const <- which(abs(grid$slope) < 1e-10)
    source_banks <- if (layout == "Varied starts")
        banks
    else list(extension$center_bank)
    for (first in seq.int(1, nrow(obs), by = 100)) {
        ii <- seq.int(first, min(first + 99, nrow(obs)))
        L <- matrix(0, length(ii), nrow(grid))
        for (j in seq_len(ncol(obs))) {
            bj <- if (layout == "Varied starts")
                1L + (j - 1L)%%4L
            else 1L
            L <- L + source_banks[[bj]][obs[ii, j], , drop = FALSE]
        }
        result[ii, "moran"] <- max.col(L, ties.method = "first")
        result[ii, "constant"] <- const[max.col(L[, const, drop = FALSE], ties.method = "first")]
    }
    result
}

read_fraction <- function(index, visit) {
    y <- if (visit == 1L)
        (index - 1L)%%(plan$D + 1L)
    else (index - 1L)%/%(plan$D + 1L)
    2 * y/plan$D
}

empirical_interpolation <- function(obs) {
    n_copies <- ncol(obs)%/%4L
    selected <- c(3L, 4L) + rep(0:(n_copies - 1L) * 4L, each = 2L)
    start_means <- vapply(1:2, function(visit) rowMeans(matrix(read_fraction(as.vector(obs[,
        selected, drop = FALSE]), visit), nrow = nrow(obs))), numeric(nrow(obs)))
    rowMeans(start_means)
}

direct_mean <- function(obs) {
    selected <- seq.int(3L, ncol(obs), by = 4L)
    rowMeans(matrix(read_fraction(as.vector(obs[, selected, drop = FALSE]), 1L), nrow = nrow(obs)))
}

rows <- list()
draws <- list()
summarize <- function(cultures, layout, target, predictor, value, truth) {
    error <- value - truth
    mse <- mean(error^2)
    data.frame(cultures = cultures, initial_cells = cultures * plan$N, reads = cultures * 2L *
        plan$D, layout = layout, target = target, predictor = predictor, n = length(value),
        truth = truth, bias = mean(error), rmse = sqrt(mse), rmse_se = sd(error^2)/sqrt(length(error))/(2 *
            sqrt(mse)), fraction_below_one_pp = mean(abs(error) <= 0.01))
}

for (k in seq_along(plan$copies)) {
    copies <- plan$copies[k]
    cultures <- 4L * copies
    for (layout in c("Varied starts", "Equilibrium starts")) {
        obs <- if (layout == "Varied starts")
            mixed[[k]]
        else equilibrium[[k]]
        fit <- fit_on_grid(obs, layout)
        fitted_held <- extension$held_mean[fit[, "moran"]]
        fitted_constant <- extension$held_mean[fit[, "constant"]]
        rows[[length(rows) + 1L]] <- summarize(cultures, layout, "Held condition", "Moran model",
            fitted_held, truth_held)
        rows[[length(rows) + 1L]] <- summarize(cultures, layout, "Held condition", "Constant relative growth",
            fitted_constant, truth_held)
        rows[[length(rows) + 1L]] <- summarize(cultures, layout, "Held condition", "Unchanged composition",
            rep(plan$held_start, nrow(obs)), truth_held)
        if (layout == "Varied starts") {
            rows[[length(rows) + 1L]] <- summarize(cultures, layout, "Held condition", "Empirical interpolation",
                empirical_interpolation(obs), truth_held)
            rows[[length(rows) + 1L]] <- summarize(cultures, layout, "Measured condition",
                "Moran model", if (copies == 48L)
                  refined_measured
                else measured_mean[fit[, "moran"]], truth_measured)
            rows[[length(rows) + 1L]] <- summarize(cultures, layout, "Measured condition",
                "Direct sample mean", direct_mean(obs), truth_measured)
        }
        draws[[paste(cultures, layout, sep = "_")]] <- list(observations = obs, fit = fit,
            held_model = fitted_held, held_constant = fitted_constant, held_empirical = if (layout ==
                "Varied starts") empirical_interpolation(obs) else NULL)
        cat("Transfer evaluation:", cultures, layout, "complete\n")
    }
}

summary <- do.call(rbind, rows)
row.names(summary) <- NULL
write.csv(summary, "results/recovery_transfer_summary.csv", row.names = FALSE)
saveRDS(list(plan = plan, truth = list(held = truth_held, measured = truth_measured), summary = summary,
    draws = draws), "results/recovery_transfer_draws.rds", compress = "xz")
save_result(list(plan = plan, truth = list(held = truth_held, measured = truth_measured), summary = summary),
    "recovery_transfer")
print(summary[, c("cultures", "layout", "target", "predictor", "rmse", "rmse_se")], row.names = FALSE)
