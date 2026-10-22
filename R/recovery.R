fit_prediction <- function(obs, z, grid, banks, pred, calibration = c("known", "pilot", "none"),
    pilot_log_sd = 0.2) {
    known <- which(abs(grid$logr) < 1e-08)
    edge <- abs(grid$gamma) == max(abs(grid$gamma)) | grid$slope %in% range(grid$slope)
    edge_unknown <- edge | abs(grid$logr) == max(abs(grid$logr))
    out <- vector("list", ceiling(nrow(obs)/100))
    for (k in seq_along(out)) {
        ii <- seq.int((k - 1) * 100 + 1, min(k * 100, nrow(obs)))
        ll <- matrix(0, length(ii), nrow(grid))
        for (j in seq_len(ncol(obs))) ll <- ll + banks[[1 + (j - 1)%%4]][obs[ii, j], , drop = FALSE]
        rows <- list()
        for (case in calibration) {
            cols <- if (case == "known")
                known
            else seq_len(nrow(grid))
            L <- ll[, cols, drop = FALSE]
            if (case == "pilot")
                L <- L - 0.5 * (outer(z[ii], grid$logr[cols], "-")/pilot_log_sd)^2
            best <- max.col(L, ties.method = "first")
            peak <- L[cbind(seq_along(ii), best)]
            accept <- 2 * (peak - L) <= qchisq(0.95, 1) + 1e-10
            ep <- pred[cols]
            ed <- if (case == "known")
                edge[cols]
            else edge_unknown[cols]
            rows[[case]] <- data.frame(row = ii, calibration = case, estimate = ep[best], lower = apply(accept,
                1, function(a) min(ep[a])), upper = apply(accept, 1, function(a) max(ep[a])),
                region_edge = apply(accept[, ed, drop = FALSE], 1, any), logr = grid$logr[cols][best],
                slope = grid$slope[cols][best], gamma = grid$gamma[cols][best])
        }
        out[[k]] <- do.call(rbind, rows)
    }
    do.call(rbind, out)
}

