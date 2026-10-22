source("R/setup.R")
source("R/design_information.R")
od <- "results"
plan <- list(seed = 21102029L, N = 80L, D = 40L, n = 2000L, cultures = 48L, slopes = c(-0.6,
    -1.2, -2.4), starts = c(0.2, 0.4, 0.6, 0.8), visits = c(4, 8), held_starts = c(0.3, 0.7),
    held_times = c(5, 6, 7), turnover = 1, equilibrium = 0.5)
base <- expand.grid(gamma = seq(-0.6, 0.6, 0.025), slope = seq(-9.6, 2.4, 0.2))
extra <- expand.grid(gamma = seq(-0.15, 0.15, 0.0125), slope = seq(-3.2, -0.2, 0.1))
key <- function(g) paste(round(g$gamma, 8), round(g$slope, 8))
extra <- extra[!key(extra) %in% key(base), , drop = FALSE]
grid <- rbind(base, extra)
grid$beta0 <- grid$gamma - 0.5 * grid$slope
targets <- expand.grid(start = plan$held_starts, time = plan$held_times)
cache <- "cache/recovery_held_sensitivity_expanded_bank.rds"
N <- plan$N
D <- plan$D
if (file.exists(cache)) {
    bank <- readRDS(cache)
    stopifnot(identical(grid, bank$grid), identical(targets, bank$targets))
} else {
    E <- vapply(0:D, function(y) dbinom(y, D, (0:N)/(2 * N)), numeric(N + 1))
    starts <- c(plan$starts, 0.5)
    banks <- lapply(starts, function(f) matrix(0, (D + 1)^2, nrow(grid)))
    prediction <- matrix(0, nrow(grid), nrow(targets))
    mass_error <- 0
    semigroup_error <- 0
    for (i in seq_len(nrow(grid))) {
        beta <- c(grid$beta0[i], grid$slope[i])
        K4 <- kernel(N, beta, 4)
        KE <- K4 %*% E
        for (j in seq_along(starts)) {
            P <- crossprod(E, K4[round(N * starts[j]) + 1, ] * KE)
            mass_error <- max(mass_error, abs(sum(P) - 1))
            banks[[j]][, i] <- log(pmax(as.vector(P), 1e-300))
        }
        K1 <- kernel(N, beta, 1)
        K <- K4
        for (t in plan$held_times) {
            K <- K %*% K1
            jj <- which(targets$time == t)
            prediction[i, jj] <- as.vector(K[round(N * targets$start[jj]) + 1, , drop = FALSE] %*%
                ((0:N)/N))
            if (i%%100L == 1L)
                semigroup_error <- max(semigroup_error, max(abs(K - kernel(N, beta, t))))
        }
        if (i%%250L == 0L)
            cat("Sensitivity probability bank", i, "/", nrow(grid), "\n")
    }
    stopifnot(mass_error < 1e-08, semigroup_error < 1e-10, all(prediction >= 0 & prediction <=
        1))
    bank <- list(grid = grid, targets = targets, banks = banks, prediction = prediction, mass_error = mass_error,
        semigroup_error = semigroup_error)
    saveRDS(bank, cache, compress = FALSE)
}

const <- which(abs(grid$slope) < 1e-10)
fit_grid <- function(obs, layout) {
    ans <- matrix(NA_integer_, nrow(obs), 3L, dimnames = list(NULL, c("moran", "constant",
        "coarse")))
    source_banks <- if (layout == "Varied starts")
        bank$banks[1:4]
    else bank$banks[5]
    for (first in seq.int(1, nrow(obs), by = 100L)) {
        ii <- seq.int(first, min(first + 99L, nrow(obs)))
        L <- matrix(0, length(ii), nrow(grid))
        for (j in seq_len(ncol(obs))) {
            bj <- if (layout == "Varied starts")
                1L + (j - 1L)%%4L
            else 1L
            L <- L + source_banks[[bj]][obs[ii, j], , drop = FALSE]
        }
        ans[ii, "moran"] <- max.col(L, ties.method = "first")
        ans[ii, "constant"] <- const[max.col(L[, const, drop = FALSE], ties.method = "first")]
        ans[ii, "coarse"] <- max.col(L[, seq_len(nrow(base)), drop = FALSE], ties.method = "first")
    }
    ans
}

read_fraction <- function(index, visit) {
    y <- if (visit == 1L)
        (index - 1L)%%(D + 1L)
    else (index - 1L)%/%(D + 1L)
    2 * y/D
}

interpolate <- function(obs, start, time) {
    lower <- max(which(plan$starts < start))
    upper <- lower + 1L
    ws <- (start - plan$starts[lower])/(plan$starts[upper] - plan$starts[lower])
    wt <- (time - plan$visits[1])/diff(plan$visits)
    value <- rep(0, nrow(obs))
    for (j in c(lower, upper)) for (v in 1:2) {
        selected <- seq.int(j, ncol(obs), by = 4L)
        w <- if (j == lower)
            1 - ws
        else ws
        w <- w * if (v == 1L)
            1 - wt
        else wt
        value <- value + w * rowMeans(matrix(read_fraction(as.vector(obs[, selected, drop = FALSE]),
            v), nrow = nrow(obs)))
    }
    value
}

saved <- readRDS("results/recovery_prediction_draws.rds")$evaluation
reference <- readRDS("results/recovery_transfer_draws.rds")$draws[["48_Equilibrium starts"]]$observations
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(plan$seed)
rows <- list()
draws <- list()
resolution <- list()
edges <- list()
summarize <- function(slope, layout, target, predictor, value, truth) {
    e <- value - truth
    rmse <- sqrt(mean(e^2))
    data.frame(slope = slope, cultures = plan$cultures, initial_cells = plan$cultures * N,
        reads = plan$cultures * 2L * D, layout = layout, start = target$start, time = target$time,
        predictor = predictor, n = length(e), truth = truth, bias = mean(e), rmse = rmse, rmse_se = if (rmse >
            0)
            sd(e^2)/sqrt(length(e))/(2 * rmse)
        else 0)
}

for (b in plan$slopes) {
    beta <- c(-0.5 * b, b)
    mixed <- Filter(function(z) z$slope == b && z$copies == 12L, saved)[[1L]]$observations
    if (b == -1.2)
        eq <- reference
    else {
        P <- as.vector(design_joint(N, round(N * 0.5), beta, plan$visits, D))
        eq <- matrix(sample.int(length(P), plan$n * plan$cultures, replace = TRUE, prob = P),
            nrow = plan$n)
    }
    for (layout in c("Varied starts", "Equilibrium starts")) {
        obs <- if (layout == "Varied starts")
            mixed
        else eq
        fit <- fit_grid(obs, layout)
        edge <- abs(grid$gamma[fit[, "moran"]]) >= 0.6 - 1e-10 | grid$slope[fit[, "moran"]] %in%
            range(base$slope)
        edges[[length(edges) + 1L]] <- data.frame(slope = b, layout = layout, n = plan$n, MLE_edge_fraction = mean(edge))
        values <- list()
        for (j in seq_len(nrow(targets))) {
            target <- targets[j, , drop = FALSE]
            truth <- sum(kernel(N, beta, target$time)[round(N * target$start) + 1, ] * (0:N)/N)
            pred <- list(`Moran model` = bank$prediction[fit[, "moran"], j], `Constant relative growth` = bank$prediction[fit[,
                "constant"], j], `Unchanged composition` = rep(target$start, nrow(obs)))
            if (layout == "Varied starts")
                pred[["Empirical interpolation"]] <- interpolate(obs, target$start, target$time)
            for (m in names(pred)) rows[[length(rows) + 1L]] <- summarize(b, layout, target,
                m, pred[[m]], truth)
            coarse <- bank$prediction[fit[, "coarse"], j]
            resolution[[length(resolution) + 1L]] <- data.frame(slope = b, layout = layout,
                start = target$start, time = target$time, coarse_rmse = sqrt(mean((coarse -
                  truth)^2)), refined_rmse = sqrt(mean((pred[["Moran model"]] - truth)^2)),
                rms_prediction_change = sqrt(mean((coarse - pred[["Moran model"]])^2)), max_prediction_change = max(abs(coarse -
                  pred[["Moran model"]])))
            values[[j]] <- list(truth = truth, prediction = pred)
        }
        draws[[paste(b, layout, sep = "_")]] <- list(slope = b, layout = layout, observations = obs,
            fit = fit, values = values)
        cat("Sensitivity fitted:", b, layout, "\n")
    }
}

summary <- do.call(rbind, rows)
resolution <- do.call(rbind, resolution)
edges <- do.call(rbind, edges)
write.csv(summary, "results/recovery_held_sensitivity_summary.csv", row.names = FALSE)
write.csv(resolution, "results/recovery_held_sensitivity_resolution.csv", row.names = FALSE)
write.csv(edges, "results/recovery_held_sensitivity_edges.csv", row.names = FALSE)
saveRDS(list(plan = plan, grid = grid, targets = targets, summary = summary, draws = draws),
    "results/recovery_held_sensitivity_draws.rds", compress = "xz")
save_result(list(plan = plan, targets = targets, summary = summary, resolution = resolution,
    edges = edges), "recovery_held_sensitivity")
print(edges)
print(resolution)
