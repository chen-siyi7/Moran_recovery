source("R/setup.R")
x <- readRDS("results/recovery_transfer_draws.rds")
base <- readRDS("cache/recovery_transfer_bank.rds")
extra <- readRDS("cache/recovery_transfer_resolution_bank.rds")
full <- readRDS("cache/recovery_prediction_bank_fine.rds")
columns <- which(abs(full$grid$logr) < 1e-10)
stopifnot(identical(full$grid[columns, , drop = FALSE], base$grid), !any(paste(extra$grid$gamma,
    extra$grid$slope) %in% paste(base$grid$gamma, base$grid$slope)))
mixed_banks <- lapply(full$banks, function(z) z[, columns, drop = FALSE])
rm(full)
gc()
prediction <- c(base$held_mean, extra$pred)
grid <- rbind(base$grid, extra$grid)
truth <- x$truth$held
fit <- function(obs, layout) {
    bb <- if (layout == "Varied starts")
        mixed_banks
    else list(base$center_bank)
    ee <- if (layout == "Varied starts")
        extra$mixed_banks
    else list(extra$center)
    ans <- integer(nrow(obs))
    for (first in seq.int(1, nrow(obs), by = 100)) {
        ii <- seq.int(first, min(first + 99, nrow(obs)))
        L <- matrix(0, length(ii), nrow(base$grid))
        X <- matrix(0, length(ii), nrow(extra$grid))
        for (j in seq_len(ncol(obs))) {
            k <- if (layout == "Varied starts")
                1L + (j - 1L)%%4L
            else 1L
            L <- L + bb[[k]][obs[ii, j], , drop = FALSE]
            X <- X + ee[[k]][obs[ii, j], , drop = FALSE]
        }
        ans[ii] <- max.col(cbind(L, X), ties.method = "first")
    }
    ans
}

rows <- list()
for (layout in c("Varied starts", "Equilibrium starts")) {
    name <- paste(192, layout, sep = "_")
    z <- x$draws[[name]]
    old <- z$held_model
    ids <- fit(z$observations, layout)
    newer <- prediction[ids]
    z$coarse_held_model <- old
    z$coarse_fit <- z$fit
    z$held_model <- newer
    z$fit[, "moran"] <- ids
    x$draws[[name]] <- z
    where <- x$summary$cultures == 192 & x$summary$layout == layout & x$summary$target == "Held condition" &
        x$summary$predictor == "Moran model"
    stopifnot(sum(where) == 1L)
    err <- newer - truth
    x$summary$bias[where] <- mean(err)
    x$summary$rmse[where] <- sqrt(mean(err^2))
    x$summary$rmse_se[where] <- sd(err^2)/sqrt(length(err))/(2 * x$summary$rmse[where])
    x$summary$fraction_below_one_pp[where] <- mean(abs(err) <= 0.01)
    rows[[length(rows) + 1L]] <- data.frame(layout = layout, n = length(err), coarse_rmse = sqrt(mean((old -
        truth)^2)), refined_rmse = x$summary$rmse[where], mean_absolute_prediction_change = mean(abs(old -
        newer)), maximum_prediction_change = max(abs(old - newer)), boundary_fraction = mean(abs(grid$gamma[ids]) >=
        0.6 - 1e-08 | grid$slope[ids] %in% range(grid$slope)))
}

x$refined_grid <- grid
result <- do.call(rbind, rows)
write.csv(x$summary, "results/recovery_transfer_summary.csv", row.names = FALSE)
write.csv(result, "results/recovery_transfer_refinement.csv", row.names = FALSE)
saveRDS(x, "results/recovery_transfer_draws.rds", compress = "xz")
save_result(x[c("plan", "truth", "summary")], "recovery_transfer")
print(result)
