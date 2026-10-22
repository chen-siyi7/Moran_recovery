source("R/setup.R")
source("R/design_information.R")
source("R/design_performance.R")
performance <- readRDS("results/design_performance.rds")
draws <- readRDS("results/design_performance_draws.rds")
plan <- performance$plan
original_grid <- performance$grid
designs <- performance$designs
coarse <- which(abs(original_grid$gamma * 10 - round(original_grid$gamma * 10)) < 1e-07 & abs(original_grid$slope *
    5 - round(original_grid$slope * 5)) < 1e-07)
extra <- expand.grid(gamma = seq(-0.6, 0.6, 0.1), slope = seq(-9.6, -5, 0.2))
grid <- rbind(original_grid[coarse, ], extra)
rows <- list()
pointwise <- list()
for (name in names(designs)) {
    d <- designs[[name]]
    fs <- unique(d$f)
    raw <- readRDS(file.path("cache/design", paste0("bank_", d$N, ".rds")))
    banks_unique <- lapply(fs, function(f) matrix(0, (d$D + 1)^2, nrow(grid)))
    if (name != "mixed")
        banks_unique[[1]][, seq_along(coarse)] <- raw$banks[[1]][, coarse]
    for (g in seq_len(nrow(grid))) {
        if (name != "mixed" && g <= length(coarse))
            next
        beta <- c(grid$gamma[g] - 0.5 * grid$slope[g], grid$slope[g])
        for (j in seq_along(fs)) banks_unique[[j]][, g] <- log(pmax(as.vector(design_joint(d$N,
            round(d$N * fs[j]), beta, plan$times, d$D)), 1e-300))
        rm(list = ls(design_cache), envir = design_cache)
    }
    banks <- if (name == "replicated")
        rep(banks_unique, 4)
    else banks_unique
    nominal <- Filter(function(x) x$design == name && abs(x$beta[1] + 0.5 * x$beta[2]) < 1e-08 &&
        abs(x$beta[2] + 1.2) < 1e-08, draws$evaluation)[[1]]
    fit <- analyse(nominal$observations, banks, grid = grid)
    fit_original <- analyse(nominal$observations, banks, columns = seq_along(coarse), grid = grid)
    rows[[name]] <- data.frame(design = name, original_rmse = sqrt(mean((fit_original$estimate +
        1.2)^2)), expanded_rmse = sqrt(mean((fit$estimate + 1.2)^2)), original_boundary = mean(fit_original$boundary),
        expanded_boundary = mean(fit$boundary), expanded_interval_edge = mean(fit$interval_edge),
        expanded_median_interval_width = median(fit$upper - fit$lower))
    cal <- Filter(function(x) x$gamma == 0, draws$calibration[[name]])[[1]]
    cutoff <- unname(quantile(cal$LR, 0.95, type = 1))
    nominal_cases <- Filter(function(x) x$design == name && abs(x$beta[1] + 0.5 * x$beta[2]) <
        1e-08, draws$evaluation)
    pointwise[[name]] <- do.call(rbind, lapply(nominal_cases, function(x) summary_row(x$fit,
        x$beta, cutoff, name, "pointwise nominal calibration")))
    cat(name, "domain check", rows[[name]]$original_rmse, rows[[name]]$expanded_rmse, "\n")
    rm(raw, banks, banks_unique)
    gc()
}

save_result(list(domain = do.call(rbind, rows), pointwise_calibration = do.call(rbind, pointwise)),
    "design_domain")
