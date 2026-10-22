source("R/setup.R")
source("R/design_information.R")
out_dir <- "results"
x <- readRDS("results/recovery_transfer_draws.rds")
p <- x$plan
primary <- readRDS("cache/recovery_transfer_bank.rds")
full <- readRDS("cache/recovery_prediction_bank_fine.rds")
base <- which(abs(full$grid$logr) < 1e-10)
grid <- full$grid[base, , drop = FALSE]
stopifnot(identical(grid, primary$grid))
mixed_bank <- lapply(full$banks, function(z) z[, base, drop = FALSE])
rm(full)
gc()
gamma <- seq(-0.15, 0.15, 0.0125)
slope <- seq(-2, -0.4, 0.1)
extra <- expand.grid(gamma = gamma, slope = slope, logr = 0)
key <- function(z) paste(round(z$gamma, 8), round(z$slope, 8))
extra <- extra[!(key(extra) %in% key(grid)), , drop = FALSE]
extra$beta0 <- extra$gamma - 0.5 * extra$slope
E <- vapply(0:p$D, function(y) dbinom(y, p$D, (0:p$N)/(2 * p$N)), numeric(p$N + 1))
more_banks <- lapply(seq_along(p$mixed_starts), function(i) matrix(0, (p$D + 1)^2, nrow(extra)))
center <- matrix(0, (p$D + 1)^2, nrow(extra))
pred <- numeric(nrow(extra))
for (i in seq_len(nrow(extra))) {
    beta <- c(extra$beta0[i], extra$slope[i])
    K4 <- kernel(p$N, beta, 4)
    KE <- K4 %*% E
    for (j in seq_along(p$mixed_starts)) {
        start <- round(p$N * p$mixed_starts[j])
        more_banks[[j]][, i] <- log(pmax(as.vector(crossprod(E, K4[start + 1, ] * KE)), 1e-300))
    }
    center[, i] <- log(pmax(as.vector(crossprod(E, K4[round(p$N * p$equilibrium_start) + 1,
        ] * KE)), 1e-300))
    K6 <- kernel(p$N, beta, p$held_time)
    pred[i] <- sum(K6[round(p$N * p$held_start) + 1, ] * (0:p$N)/p$N)
}

new_pred <- c(primary$held_mean, pred)
saveRDS(list(grid = extra, mixed_banks = more_banks, center = center, pred = pred), "cache/recovery_transfer_resolution_bank.rds",
    compress = FALSE)
fit <- function(obs, layout, refined) {
    bb <- if (layout == "Varied starts")
        mixed_bank
    else list(primary$center_bank)
    ee <- if (layout == "Varied starts")
        more_banks
    else list(center)
    ans <- numeric(nrow(obs))
    for (first in seq.int(1, nrow(obs), by = 50)) {
        ii <- seq.int(first, min(first + 49, nrow(obs)))
        L <- matrix(0, length(ii), nrow(grid))
        X <- matrix(0, length(ii), nrow(extra))
        for (j in seq_len(ncol(obs))) {
            k <- if (layout == "Varied starts")
                1 + (j - 1)%%4
            else 1
            L <- L + bb[[k]][obs[ii, j], , drop = FALSE]
            if (refined)
                X <- X + ee[[k]][obs[ii, j], , drop = FALSE]
        }
        score <- if (refined)
            cbind(L, X)
        else L
        ans[ii] <- new_pred[max.col(score, ties.method = "first")]
    }
    ans
}

rows <- list()
for (layout in c("Varied starts", "Equilibrium starts")) {
    z <- x$draws[[paste(192, layout, sep = "_")]]
    obs <- z$observations[1:500, , drop = FALSE]
    a <- fit(obs, layout, FALSE)
    b <- fit(obs, layout, TRUE)
    original <- if (is.null(z$coarse_held_model))
        z$held_model
    else z$coarse_held_model
    stopifnot(max(abs(a - original[1:500])) < 1e-12)
    rows[[length(rows) + 1]] <- data.frame(layout = layout, n = nrow(obs), original_rmse = sqrt(mean((a -
        x$truth$held)^2)), refined_rmse = sqrt(mean((b - x$truth$held)^2)), mean_absolute_prediction_change = mean(abs(a -
        b)), maximum_prediction_change = max(abs(a - b)))
}

result <- do.call(rbind, rows)
write.csv(result, "results/recovery_transfer_resolution.csv", row.names = FALSE)
print(result)
