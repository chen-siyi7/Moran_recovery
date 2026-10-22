source("R/setup.R")
source("R/design_information.R")
source("R/design_robustness.R")
base <- list(kappa = Inf, random_start = FALSE, tau = 0, unknown_r = FALSE, unknown_f = FALSE,
    unknown_tau = FALSE, calibration_cells = 0, Nfactor = 1)
scenario <- function(...) modifyList(base, list(...))
cases <- list(ideal = base, reads_k200 = scenario(kappa = 200), reads_k50 = scenario(kappa = 50),
    random_initial_count = scenario(random_start = TRUE), initial_calibration20 = scenario(random_start = TRUE,
        unknown_f = TRUE, calibration_cells = 20), initial_calibration200 = scenario(random_start = TRUE,
        unknown_f = TRUE, calibration_cells = 200), unknown_turnover = scenario(unknown_r = TRUE),
    baseline_sd01 = scenario(tau = 0.1), baseline_sd03 = scenario(tau = 0.3), baseline_sd06 = scenario(tau = 0.6),
    baseline_sd03_unknown = scenario(tau = 0.3, unknown_tau = TRUE), combined = scenario(kappa = 50,
        random_start = TRUE, unknown_f = TRUE, calibration_total = 200, unknown_r = TRUE, tau = 0.3,
        unknown_tau = TRUE), smaller_N = scenario(Nfactor = 0.5), larger_N = scenario(Nfactor = 2))

designs <- list(larger = list(N = 320, f = 0.5, D = 160), replicated = list(N = 80, f = rep(0.5,
    4), D = 40), mixed = list(N = 80, f = c(0.2, 0.4, 0.6, 0.8), D = 40))
plan <- list(cases = cases, designs = designs, primary_beta = c(0.6, -1.2), primary_T = 8,
    pilot_slopes = c(-0.6, -1.2, -2.4), pilot_horizons = c(4, 8), pilot_cases = c("ideal",
        "combined"))
rows <- list()
details <- list()
counter <- 0L
derivative_check <- NULL
run <- function(name, case, b, T) {
    d <- designs[[name]]
    sc <- cases[[case]]
    d$N <- as.integer(d$N * sc$Nfactor)
    v <- robust_information(d, c(-0.5 * b, b), T, sc)
    counter <<- counter + 1L
    rows[[counter]] <<- data.frame(design = name, scenario = case, slope = b, horizon = T,
        information = v$information, N = d$N, extra_initial_calibration_cells = if (!is.null(sc$calibration_total))
            sc$calibration_total
        else length(d$f) * sc$calibration_cells)
    details[[counter]] <<- v
    cat(name, case, b, T, v$information, "\n")
    rm(list = ls(design_cache), envir = design_cache)
    v
}

for (case in names(cases)) for (name in names(designs)) run(name, case, -1.2, 8)
for (b in plan$pilot_slopes) for (T in plan$pilot_horizons) if (!(b == -1.2 && T == 8)) for (case in plan$pilot_cases) for (name in names(designs)) run(name,
    case, b, T)
check <- robust_information(designs$mixed, c(0.6, -1.2), 8, cases$combined, step = 1e-04)
rows <- do.call(rbind, rows)
ref <- rows$information[rows$design == "mixed" & rows$scenario == "combined" & rows$slope ==
    -1.2 & rows$horizon == 8]
derivative_error <- abs(check$information - ref)/max(ref, 1e-10)
stopifnot(derivative_error < 2e-04)
old <- readRDS("results/practical_design.rds")
oldvals <- sapply(c("One larger population at 0.5", "Four populations at 0.5", "Four mixed starts; shared baseline"),
    function(n) Filter(function(x) x$name == n && x$slope == -1.2 && x$horizon == 8, old$allocations)[[1]]$efficient_information)
newvals <- rows$information[rows$scenario == "ideal" & rows$slope == -1.2 & rows$horizon ==
    8]
identity_error <- max(abs(oldvals - newvals))
stopifnot(identity_error < 1e-07)
checks <- list(ideal_recovery_max_error = identity_error, combined_derivative_relative_error = derivative_error,
    normalization_max_error = max(vapply(details, `[[`, numeric(1), "maximum_probability_error")))
save_result(list(plan = plan, summary = rows, details = details, checks = checks), "design_robustness")
cat("Robustness study complete\n")
