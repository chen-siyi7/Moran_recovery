wilson <- function(x, n) {
    p <- x/n
    z <- qnorm(0.975)
    den <- 1 + z * z/n
    mid <- (p + z * z/(2 * n))/den
    half <- z * sqrt(p * (1 - p)/n + z * z/(4 * n * n))/den
    c(lower = mid - half, upper = mid + half)
}

draw <- function(design, beta, n, times = c(4, 8)) sapply(design$f, function(f) {
    prob <- as.vector(design_joint(design$N, round(design$N * f), beta, times, design$D))
    sample.int(length(prob), n, replace = TRUE, prob = prob)
})

analyse <- function(obs, banks, grid, columns = seq_len(nrow(grid))) {
    g <- grid[columns, ]
    groups <- split(seq_len(nrow(g)), round(g$slope, 8))
    values <- as.numeric(names(groups))
    null <- which(abs(values + 1.2) < 1e-08)
    out <- vector("list", ceiling(nrow(obs)/500))
    for (k in seq_along(out)) {
        idx <- seq.int((k - 1) * 500 + 1, min(k * 500, nrow(obs)))
        ll <- matrix(0, length(idx), length(columns))
        for (j in seq_len(ncol(obs))) ll <- ll + banks[[j]][obs[idx, j], columns, drop = FALSE]
        best <- max.col(ll, ties.method = "first")
        peak <- ll[cbind(seq_along(idx), best)]
        profiles <- vapply(groups, function(ii) apply(ll[, ii, drop = FALSE], 1, max), numeric(length(idx)))
        accept <- 2 * (peak - profiles) <= qchisq(0.95, 1) + 1e-10
        lower <- apply(accept, 1, function(z) min(values[z]))
        upper <- apply(accept, 1, function(z) max(values[z]))
        out[[k]] <- data.frame(estimate = g$slope[best], gamma = g$gamma[best], lower = lower,
            upper = upper, LR = pmax(0, 2 * (peak - profiles[, null])), boundary = best %in%
                which(g$slope %in% range(g$slope) | g$gamma %in% range(g$gamma)), interval_edge = lower ==
                min(values) | upper == max(values))
    }
    do.call(rbind, out)
}

summary_row <- function(fit, beta, cutoff, design, scenario) {
    n <- nrow(fit)
    error <- fit$estimate - beta[2]
    rejected <- fit$LR > cutoff
    coverage <- fit$lower <= beta[2] + 1e-08 & fit$upper >= beta[2] - 1e-08
    se_mse <- sd(error^2)/sqrt(n)
    mse <- mean(error^2)
    ci <- wilson(sum(rejected), n)
    cv <- wilson(sum(coverage), n)
    data.frame(design = design, scenario = scenario, gamma = beta[1] + 0.5 * beta[2], slope = beta[2],
        n = n, rejection = mean(rejected), rejection_lower = ci[1], rejection_upper = ci[2],
        bias = mean(error), rmse = sqrt(mse), rmse_se = se_mse/(2 * sqrt(mse)), coverage = mean(coverage),
        coverage_lower = cv[1], coverage_upper = cv[2], median_interval_width = median(fit$upper -
            fit$lower), boundary_fraction = mean(fit$boundary), interval_edge_fraction = mean(fit$interval_edge),
        cutoff = cutoff)
}

