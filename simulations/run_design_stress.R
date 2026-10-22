source("R/setup.R")
source("R/design_information.R")
source("R/design_robustness.R")
source("R/design_performance.R")
performance <- readRDS("results/design_performance.rds")
plan <- performance$plan
grid <- performance$grid
designs <- performance$designs
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(11102026)
stress_plan <- list(seed = 11102026, experiments_per_case = 4000L, scenarios = c("overdispersed_k50",
    "baseline_sd03", "random_start", "turnover_half", "combined"), true_slope = -1.2, true_mean_intercept = 0.6)
rows <- list()
draws <- list()
i <- 0L
for (name in names(designs)) {
    d <- designs[[name]]
    cache <- file.path("cache/design", paste0("bank_", d$N, ".rds"))
    raw <- readRDS(cache)
    stopifnot(identical(raw$grid, grid))
    banks <- raw$banks
    if (name == "replicated")
        banks <- rep(banks, 4)
    if (name == "mixed") {
        banks <- lapply(d$f, function(f) matrix(0, (d$D + 1)^2, nrow(grid)))
        for (g in seq_len(nrow(grid))) {
            beta <- c(grid$gamma[g] - 0.5 * grid$slope[g], grid$slope[g])
            for (j in seq_along(d$f)) banks[[j]][, g] <- log(pmax(as.vector(design_joint(d$N,
                round(d$N * d$f[j]), beta, plan$times, d$D)), 1e-300))
            rm(list = ls(design_cache), envir = design_cache)
        }
    }
    cutoff <- unique(performance$summary$cutoff[performance$summary$design == name])
    stopifnot(length(cutoff) == 1)
    for (sc in stress_plan$scenarios) {
        kappa <- if (sc %in% c("overdispersed_k50", "combined"))
            50
        else Inf
        tau <- if (sc %in% c("baseline_sd03", "combined"))
            0.3
        else 0
        random_start <- sc %in% c("random_start", "combined")
        r <- if (sc == "turnover_half")
            0.5
        else 1
        obs <- sapply(d$f, function(f) {
            p <- as.vector(robust_joint(d$N, f, c(0.6, -1.2), 8, d$D, r, kappa, random_start,
                tau))
            sample.int(length(p), stress_plan$experiments_per_case, replace = TRUE, prob = p)
        })
        fit <- analyse(obs, banks, grid = grid)
        i <- i + 1L
        rows[[i]] <- summary_row(fit, c(0.6, -1.2), cutoff, name, sc)
        draws[[i]] <- list(design = name, scenario = sc, observations = obs, fit = fit)
        cat(name, sc, "rejection", rows[[i]]$rejection, "RMSE", rows[[i]]$rmse, "\n")
    }
    rm(banks, raw)
    gc()
}

save_result(list(plan = stress_plan, summary = do.call(rbind, rows)), "design_stress")
saveRDS(draws, "results/design_stress_draws.rds", compress = "xz")
