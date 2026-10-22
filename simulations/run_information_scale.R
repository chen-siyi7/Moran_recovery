source("R/setup.R")
scaling <- readRDS("results/information_scaling.rds")
design <- readRDS("results/practical_design.rds")
result <- list()
g <- expand.grid(p = c(0.2, 0.35, 0.5, 0.65, 0.8), slope = c(-0.3, -1.2, -4), T = c(0.5, 2,
    8, 32), r = c(0.5, 1, 2))
g$J <- mapply(equilibrium_limit, g$p, g$slope, g$T, g$r)
g$lambda <- -g$r * g$p * (1 - g$p) * g$slope
g$u <- 2 * g$lambda * g$T
g$log_scale <- g$slope^2 * g$J
g$formula <- ((1 - g$p)^2 + g$p^2)/2 * (g$u - 1 + exp(-g$u))
stopifnot(max(abs(g$log_scale - g$formula)/g$formula) < 1e-10)
for (p in unique(g$p)) for (T in unique(g$T)) for (r in unique(g$r)) {
    sub <- g[g$p == p & g$T == T & g$r == r, ]
    sub <- sub[order(-sub$slope), ]
    stopifnot(all(diff(sub$J) < 0), all(diff(sub$log_scale) > 0))
}

result$log_scale_identity <- list(grid_points = nrow(g), max_relative_error = max(abs(g$log_scale -
    g$formula)/g$formula), reference = list(p = 0.5, slope = -1.2, r = 1, T = 8, lambda = 0.3,
    relaxation_times = 2.4, J = equilibrium_limit(0.5, -1.2, 8), log_scale_information = 1.44 *
        equilibrium_limit(0.5, -1.2, 8)))

ratio <- sapply(c(0.2, 0.35, 0.5, 0.65, 0.8), function(p) {
    a <- rate_densities(p, c(0, 0))
    z <- p
    psi <- a$weight
    drift <- a$plus * (1 - z) + a$minus * z
    G <- a$plus + a$minus
    psi/(drift^2/G)
})

stopifnot(max(abs(ratio - 2 * ((1 - c(0.2, 0.35, 0.5, 0.65, 0.8))^2 + c(0.2, 0.35, 0.5, 0.65,
    0.8)^2))) < 1e-12)
result$diffusion_ratio <- list(p = c(0.2, 0.35, 0.5, 0.65, 0.8), ratio = ratio)
cases <- list()
for (x in scaling$finite_departures) {
    lim <- equilibrium_kl_limit(x$equilibrium, x$durations, x$slopes_p, x$constant_comparator_slope)
    stopifnot(abs(lim$path_kl_limit - x$path_kl_limit) < 1e-12, abs(lim$limiting_power_ceiling -
        x$limiting_power_ceiling) < 1e-10)
    last <- x$finite_N[[length(x$finite_N)]]
    cases[[x$case]] <- list(equilibrium = x$equilibrium, durations = x$durations, slopes = x$slopes_p,
        comparator_slope = x$constant_comparator_slope, horizon = sum(x$durations), limit_kl_nats = x$path_kl_limit,
        limit_power_ceiling = x$limiting_power_ceiling, largest_N = last$N, power_ceiling_at_largest_N = last$power_ceiling)
}

result$figure2b <- cases
grid <- do.call(rbind, lapply(design$population_depth, function(x) data.frame(N = x$N, start = x$initial_fraction,
    depth = x$depth_per_visit, observed = x$efficient_information, complete_path = x$path_information)))
grid <- grid[order(grid$start, grid$depth, grid$N), ]
stopifnot(all(grid$observed < grid$complete_path))
for (st in unique(grid$start)) {
    p <- unique(grid[grid$start == st, c("N", "complete_path")])
    p <- p[order(p$N), ]
    if (st == 0.2)
        stopifnot(all(diff(p$complete_path) > 0))
}

for (st in unique(grid$start)) for (D in c(10, 40)) {
    o <- grid[grid$start == st & grid$depth == D, ]
    stopifnot(all(diff(o$observed) < 0))
}

result$sequencing_grid <- grid
v <- function(st, D, N) grid$observed[grid$start == st & grid$depth == D & grid$N == N]
pth <- function(st, N) unique(grid$complete_path[grid$start == st & grid$N == N])
save_result(result, "information_scale")
write.csv(grid, "results/sequencing_grid.csv", row.names = FALSE)
