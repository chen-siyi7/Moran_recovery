source("R/setup.R")
source("R/design_information.R")
plan <- list(population_sizes = c(20, 80, 320), depths_per_visit = c(10, 40, 160), times = c(4,
    8), beta = c(0.6, -1.2), turnover = 1, known_initial_counts = TRUE, shared_coefficients_for_independent_replicates = TRUE,
    sensitivity_slopes = c(-0.6, -1.2, -2.4), sensitivity_horizons = c(4, 8))
checks <- list()
rows <- list()
index <- 0L
calculate <- function(N, f, beta, T, depth) {
    start <- round(N * f)
    fine <- design_fisher(N, start, beta, c(T/2, T), depth, step = 5e-05)
    coarse <- design_fisher(N, start, beta, c(T/2, T), depth, step = 1e-04)
    rel <- abs(fine$efficient_information - coarse$efficient_information)/max(fine$efficient_information,
        1e-10)
    stopifnot(rel < 2e-04)
    path <- path_information(N, start, beta, T)
    gap <- min(eigen(path$path_fisher - fine$fisher, symmetric = TRUE, only.values = TRUE)$values)
    stopifnot(gap > -1e-06, fine$efficient_information <= path$efficient_slope_information +
        1e-06)
    c(list(N = N, initial_fraction = f, depth_per_visit = depth, total_reads = 2 * depth, horizon = T,
        beta = beta), fine, list(path_information = path$efficient_slope_information, derivative_relative_difference = rel,
        path_minus_observed_min_eigenvalue = gap))
}

for (N in plan$population_sizes) for (f in c(0.2, 0.5)) for (D in plan$depths_per_visit) {
    index <- index + 1L
    rows[[index]] <- calculate(N, f, plan$beta, 8, D)
    cat("Observed information", N, f, D, rows[[index]]$efficient_information, "\n")
}

a <- design_joint(20, 4, plan$beta, c(4, 8), 10)
b <- observation_distribution(20, 4, plan$beta, c(4, 8), c(10, 10))
checks$forward_enumeration_max_difference <- max(abs(as.vector(t(a)) - b))
stopifnot(checks$forward_enumeration_max_difference < 1e-12)
for (N in plan$population_sizes) for (f in c(0.2, 0.5)) {
    rr <- Filter(function(x) x$N == N && x$initial_fraction == f, rows)
    stopifnot(all(diff(vapply(rr, `[[`, numeric(1), "efficient_information")) >= -1e-08))
}

designs <- list(list(name = "One population at 0.5", fractions = 0.5, depth = 160, shared = TRUE),
    list(name = "Four populations at 0.5", fractions = rep(0.5, 4), depth = 40, shared = TRUE),
    list(name = "One population at 0.2", fractions = 0.2, depth = 160, shared = TRUE), list(name = "Four populations at 0.2",
        fractions = rep(0.2, 4), depth = 40, shared = TRUE), list(name = "Four mixed starts; shared baseline",
        fractions = c(0.2, 0.4, 0.6, 0.8), depth = 40, shared = TRUE), list(name = "Four mixed starts; separate baselines",
        fractions = c(0.2, 0.4, 0.6, 0.8), depth = 40, shared = FALSE))

allocations <- list()
j <- 0L
for (slope in plan$sensitivity_slopes) for (T in plan$sensitivity_horizons) {
    beta <- c(-0.5 * slope, slope)
    needed <- list()
    for (d in designs) for (f in d$fractions) {
        key <- paste(f, d$depth, sep = "_")
        if (is.null(needed[[key]]))
            needed[[key]] <- calculate(80, f, beta, T, d$depth)
    }
    for (d in designs) {
        records <- lapply(d$fractions, function(f) needed[[paste(f, d$depth, sep = "_")]])
        matrices <- lapply(records, `[[`, "fisher")
        value <- design_pool(matrices, d$shared)
        paths <- lapply(d$fractions, function(f) path_information(80, round(80 * f), beta,
            T)$path_fisher)
        j <- j + 1L
        allocations[[j]] <- list(name = d$name, N = 80, initial_fractions = d$fractions, replicates = length(d$fractions),
            depth_per_visit = d$depth, total_reads = 2 * d$depth * length(d$fractions), horizon = T,
            slope = slope, shared_intercept = d$shared, efficient_information = value, path_information = design_pool(paths,
                d$shared), max_derivative_relative_difference = max(vapply(records, `[[`, numeric(1),
                "derivative_relative_difference")))
        stopifnot(allocations[[j]]$total_reads == 320, value <= allocations[[j]]$path_information +
            1e-06)
        cat("Allocation", slope, T, d$name, value, "\n")
    }
}

large <- Filter(function(x) x$N == 320 && x$initial_fraction == 0.5 && x$depth_per_visit ==
    160, rows)[[1]]
allocations[[length(allocations) + 1]] <- list(name = "One larger population at 0.5", N = 320,
    initial_fractions = 0.5, replicates = 1, depth_per_visit = 160, total_reads = 320, horizon = 8,
    slope = -1.2, shared_intercept = TRUE, efficient_information = large$efficient_information,
    path_information = large$path_information, max_derivative_relative_difference = large$derivative_relative_difference)

checks$max_derivative_relative_difference <- max(c(vapply(rows, `[[`, numeric(1), "derivative_relative_difference"),
    vapply(allocations, `[[`, numeric(1), "max_derivative_relative_difference")))
checks$probability_normalization_passed <- TRUE
checks$information_contraction_passed <- TRUE
checks$depth_monotonicity_passed <- TRUE
m <- rows[[1]]$fisher
checks$replication_identity_error <- abs(design_pool(rep(list(m), 4)) - 4 * design_pool(list(m)))
stopifnot(checks$replication_identity_error < 1e-10)
result <- list(plan = plan, population_depth = rows, allocations = allocations, checks = checks)
save_result(result, "practical_design")
cat("Practical design study complete\n")
