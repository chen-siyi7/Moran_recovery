source("R/setup.R")
result <- list(turnover = 1, beta = c(0.6, -1.2), horizon = 8, equilibrium_limit = equilibrium_limit(0.5,
    -1.2, 8), off_equilibrium_limit = deterministic_limit(0.1, c(0.6, -1.2), 8), population_scaling = list(),
    equilibrium_checks = list(), finite_departures = list())
for (N in c(20, 40, 80, 160, 320, 640, 1280, 2560)) for (f in c(0.1, 0.5)) {
    began <- clock_seconds()
    v <- path_information(N, round(N * f), c(0.6, -1.2), 8)
    v$occupation_times <- NULL
    result$population_scaling[[length(result$population_scaling) + 1]] <- c(list(N = N, initial_fraction = f),
        v, list(seconds = clock_seconds() - began))
    cat("Information", N, f, v$efficient_slope_information, "\n")
}

for (p in c(0.3, 0.5, 0.7)) for (s in c(-0.5, -1.2, -2)) for (N in c(100, 400, 1600)) {
    v <- path_information(N, round(N * p), c(-p * s, s), 4)
    v$occupation_times <- NULL
    limit <- equilibrium_limit(p, s, 4)
    result$equilibrium_checks[[length(result$equilibrium_checks) + 1]] <- c(list(N = N, equilibrium = p,
        slope = s, horizon = 4, limit = limit), v, list(relative_error = abs(v$efficient_slope_information -
        limit)/limit))
}

for (name in c("fixed_vs_neutral", "changing_restoration")) {
    durations <- if (name == "fixed_vs_neutral")
        8
    else c(4, 4)
    slopes <- if (length(durations) == 1)
        -1.2
    else c(-1, -0.2)
    limit <- equilibrium_kl_limit(0.5, durations, slopes, if (length(durations) == 1)
        0
    else NULL)
    comparator <- if (length(durations) == 1)
        0
    else limit$best_fixed_slope_with_same_equilibrium
    row <- c(list(case = name, equilibrium = 0.5, durations = durations, slopes_p = slopes,
        constant_comparator_slope = comparator), limit, list(finite_N = list()))
    for (N in c(20, 40, 80, 160, 320, 640, 1280, 2560)) row$finite_N[[length(row$finite_N) +
        1]] <- c(list(N = N), matched_kl(N, 0.5, durations, slopes, comparator))
    result$finite_departures[[length(result$finite_departures) + 1]] <- row
}

save_result(result, "information_scaling")
design <- list(information_model = path_information(40, 4, c(0.6, -1.2), 8, c(0.48, 0)), information_designs = list(),
    frequency_spread = list())
for (total in c(20, 40, 80)) for (visits in c(2, 4)) {
    times <- seq(8/visits, 8, length.out = visits)
    depths <- rep(total/visits, visits)
    began <- clock_seconds()
    p <- observation_distribution(40, 4, c(0.6, -1.2), times, depths)
    q <- observation_distribution(40, 4, c(0.48, 0), times, depths)
    positive <- p > 0
    kl <- sum(p[positive] * log(p[positive]/q[positive]))
    stopifnot(abs(sum(p) - 1) < 1e-10, abs(sum(q) - 1) < 1e-10, kl <= design$information_model$path_kl +
        1e-10)
    design$information_designs[[length(design$information_designs) + 1]] <- list(total_reads = total,
        visits = visits, times = times, depths = depths, histories = length(p), p_mass = sum(p),
        q_mass = sum(q), observed_kl = kl, power_ceiling = power_ceiling(kl), seconds = clock_seconds() -
            began)
}

for (start in c(4, 12, 20, 28, 36)) for (T in c(1, 2, 4, 8)) {
    info <- path_information(40, start, c(0.6, -1.2), T, c(0.6 - 1.2 * start/40, 0))
    occ <- info$occupation_times
    info$occupation_times <- NULL
    design$frequency_spread[[length(design$frequency_spread) + 1]] <- c(list(N = 40, start = start,
        horizon = T, mean_squared_frequency_displacement = sum(occ * ((0:40)/40 - start/40)^2)/T),
        info)
}

save_result(design, "information_designs")
cat("Information and read-allocation analyses complete\n")
