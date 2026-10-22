source("R/setup.R")
source("R/design_information.R")
dir.create("cache/design", recursive = TRUE, showWarnings = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(10102026)
plan <- list(seed = 10102026, gamma = seq(-0.6, 0.6, 0.05), slopes = seq(-4.8, 1.2, 0.1), calibration_gamma = c(-0.2,
    -0.1, 0, 0.1, 0.2), calibration_slope = -1.2, calibration_replicates_per_point = 5000L,
    evaluation_replicates_per_point = 4000L, evaluation_null_gamma = c(-0.2, -0.05, 0, 0.05,
        0.2), evaluation_alternative_slopes = c(-0.6, -2.4), times = c(4, 8), total_initial_cells = 320,
    total_reads = 320)

grid <- expand.grid(gamma = plan$gamma, slope = plan$slopes)
designs <- list(larger = list(N = 320, f = 0.5, D = 160), replicated = list(N = 80, f = rep(0.5,
    4), D = 40), mixed = list(N = 80, f = c(0.2, 0.4, 0.6, 0.8), D = 40))
source("R/design_performance.R")
all_rows <- list()
all_draws <- list()
calibrations <- list()
grid_checks <- list()
i <- 0L
for (name in names(designs)) {
    d <- designs[[name]]
    unique_f <- unique(d$f)
    bank_file <- file.path("cache", "design", paste0("bank_", d$N, ".rds"))
    if (file.exists(bank_file)) {
        raw <- readRDS(bank_file)
        stopifnot(identical(raw$grid, grid))
        banks_unique <- raw$banks
    }
    else {
        banks_unique <- lapply(unique_f, function(f) matrix(0, (d$D + 1)^2, nrow(grid)))
        for (g in seq_len(nrow(grid))) {
            beta <- c(grid$gamma[g] - 0.5 * grid$slope[g], grid$slope[g])
            for (j in seq_along(unique_f)) banks_unique[[j]][, g] <- log(pmax(as.vector(design_joint(d$N,
                round(d$N * unique_f[j]), beta, plan$times, d$D)), 1e-300))
            if (g%%100 == 0)
                cat(name, "likelihood grid", g, "/", nrow(grid), "\n")
            rm(list = ls(design_cache), envir = design_cache)
        }
        saveRDS(list(grid = grid, banks = banks_unique, fractions = unique_f), bank_file, compress = FALSE)
    }
    if (name == "mixed") {
        banks_unique <- lapply(d$f, function(f) {
            m <- matrix(0, (d$D + 1)^2, nrow(grid))
            for (g in seq_len(nrow(grid))) {
                beta <- c(grid$gamma[g] - 0.5 * grid$slope[g], grid$slope[g])
                m[, g] <- log(pmax(as.vector(design_joint(d$N, round(d$N * f), beta, plan$times,
                  d$D)), 1e-300))
                rm(list = ls(design_cache), envir = design_cache)
            }
            cat("Mixed bank at initial fraction", f, "complete\n")
            m
        })
    }
    banks <- if (name == "replicated")
        rep(banks_unique, 4)
    else banks_unique
    calibration <- lapply(plan$calibration_gamma, function(gamma) {
        beta <- c(gamma + 0.6, -1.2)
        obs <- draw(d, beta, plan$calibration_replicates_per_point)
        fit <- analyse(obs, banks, grid = grid)
        list(gamma = gamma, cutoff = unname(quantile(fit$LR, 0.95, type = 1)), observations = obs,
            LR = fit$LR)
    })
    cutoff <- max(vapply(calibration, `[[`, numeric(1), "cutoff"))
    calibrations[[name]] <- calibration
    scenarios <- rbind(data.frame(gamma = plan$evaluation_null_gamma, slope = -1.2), data.frame(gamma = 0,
        slope = plan$evaluation_alternative_slopes))
    for (j in seq_len(nrow(scenarios))) {
        beta <- c(scenarios$gamma[j] - 0.5 * scenarios$slope[j], scenarios$slope[j])
        obs <- draw(d, beta, plan$evaluation_replicates_per_point)
        fit <- analyse(obs, banks, grid = grid)
        i <- i + 1L
        all_rows[[i]] <- summary_row(fit, beta, cutoff, name, if (j <= 5)
            "null"
        else "alternative")
        all_draws[[i]] <- list(design = name, beta = beta, observations = obs, fit = fit)
        if (j == 3) {
            coarse <- which(abs(grid$gamma * 10 - round(grid$gamma * 10)) < 1e-07 & abs(grid$slope *
                5 - round(grid$slope * 5)) < 1e-07)
            fit_coarse <- analyse(obs, banks, columns = coarse, grid = grid)
            grid_checks[[name]] <- list(coarse_gamma_step = 0.1, coarse_slope_step = 0.2, fine_gamma_step = 0.05,
                fine_slope_step = 0.1, fine_rmse = sqrt(mean((fit$estimate - beta[2])^2)),
                coarse_rmse = sqrt(mean((fit_coarse$estimate - beta[2])^2)), fine_coverage = mean(fit$lower <=
                  beta[2] + 1e-08 & fit$upper >= beta[2] - 1e-08), coarse_coverage = mean(fit_coarse$lower <=
                  beta[2] + 1e-08 & fit_coarse$upper >= beta[2] - 1e-08), rejection_disagreement_at_fine_cutoff = mean((fit$LR >
                  cutoff) != (fit_coarse$LR > cutoff)))
        }
        cat(name, "evaluation", j, "rejection", all_rows[[i]]$rejection, "RMSE", all_rows[[i]]$rmse,
            "coverage", all_rows[[i]]$coverage, "\n")
    }
    rm(banks, banks_unique)
    gc()
}

results <- do.call(rbind, all_rows)
rownames(results) <- NULL
save_result(list(plan = plan, designs = designs, grid = grid, summary = results, grid_checks = grid_checks),
    "design_performance")
saveRDS(list(calibration = calibrations, evaluation = all_draws), "results/design_performance_draws.rds",
    compress = "xz")
cat("Performance study complete\n")
