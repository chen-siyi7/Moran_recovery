options(digits = 15)
output_path <- "tpb_revision/results/forecast_limit_constants.csv"
eta_P <- function(f) -1.2 * (f - 0.5)
eta_Q <- function(f) eta_P(f) + 2 * (f - 0.5)^2
r <- 1; p <- 0.5; b <- -1.2; duration <- 8; delta_q <- 2

R <- r * p * (1 - p)
lambda <- -R * b
c_eq <- R * ((1 - p)^2 + p^2)
v <- function(t) R * (1 - exp(-2 * lambda * t)) / lambda
kappa <- 3 * c_eq * delta_q^2 / 8 *
  integrate(function(t) v(t)^2, 0, duration, rel.tol = 1e-12)$value

rates <- function(N, eta) {
  f <- (0:N) / N
  w <- exp(eta(f))
  base <- N * r * f * (1 - f) / (1 - f + f * w)
  list(up = base * w, down = base)
}
affinity <- function(N) {
  P <- rates(N, eta_P); Q <- rates(N, eta_Q)
  up <- sqrt(P$up * Q$up); down <- sqrt(P$down * Q$down)
  diag_m <- -(P$up + P$down + Q$up + Q$down) / 2
  apply_m <- function(x) {
    diag_m * x + up * c(x[-1], 0) + down * c(0, x[-length(x)])
  }

  omega <- max(-diag_m)
  mean_jumps <- omega * duration
  n_max <- ceiling(mean_jumps + 12 * sqrt(mean_jumps) + 50)
  weights <- dpois(0:n_max, mean_jumps)
  stopifnot(1 - sum(weights) < 1e-13)
  x <- rep(1, N + 1)
  total <- weights[1] * x
  for (n in seq_len(n_max)) {
    x <- x + apply_m(x) / omega
    total <- total + weights[n + 1] * x
  }
  k0 <- floor(N * p + 0.5 - 1e-12)

  M <- diag(diag_m)
  M[cbind(1:N, 2:(N + 1))] <- up[1:N]
  M[cbind(2:(N + 1), 1:N)] <- down[2:(N + 1)]
  krylov <- expm::expAtv(M, rep(1, N + 1), t = duration, tol = 1e-13)$eAtv
  stopifnot(abs(total[k0 + 1] - krylov[k0 + 1]) < 1e-10)
  total[k0 + 1]
}
N <- 1280L
A_N <- affinity(N)
lower_bound_m_equals_N <- (1 - sqrt(1 - A_N^(2 * N))) / 2

limit_test_error <- function(gamma) pnorm(-sqrt(2 * gamma * kappa))
limit_normalized_rmse <- function(gamma) {
  m <- -4 * gamma * kappa; s <- sqrt(8 * gamma * kappa)
  sqrt(2 * integrate(function(u) plogis(u) * dnorm(u, m, s), -Inf, Inf, rel.tol = 1e-12)$value)
}

result <- data.frame(
  quantity = c("kappa", "affinity_N1280_T8", "test_error_lower_bound_N1280_m1280",
               "limit_test_error_gamma_0.25", "limit_test_error_gamma_1", "limit_test_error_gamma_4",
               "limit_normalized_rmse_gamma_0.25", "limit_normalized_rmse_gamma_1",
               "limit_normalized_rmse_gamma_4", "N_times_one_minus_affinity_N1280"),
  value = c(kappa, A_N, lower_bound_m_equals_N,
            limit_test_error(0.25), limit_test_error(1), limit_test_error(4),
            limit_normalized_rmse(0.25), limit_normalized_rmse(1), limit_normalized_rmse(4),
            N * (1 - A_N)),
  reported = c("0.71971", "0.99943247", "0.0623", "27.43%", "11.51% (0.1151)", "0.82%",
               "0.852", "0.5769", "0.158", "close to kappa"))

check <- function(value, reported, digits) stopifnot(round(value, digits) == reported)
check(kappa, 0.71971, 5)
check(A_N, 0.99943247, 8)
check(lower_bound_m_equals_N, 0.0623, 4)
check(100 * limit_test_error(0.25), 27.43, 2)
check(limit_test_error(1), 0.1151, 4)
check(100 * limit_test_error(4), 0.82, 2)
check(limit_normalized_rmse(0.25), 0.852, 3)
check(limit_normalized_rmse(1), 0.5769, 4)
check(limit_normalized_rmse(4), 0.158, 3)
V <- integrate(v, 0, duration, rel.tol = 1e-12)$value
V2 <- integrate(function(t) v(t)^2, 0, duration, rel.tol = 1e-12)$value
retained <- 1 - V^2 / (3 * duration * V2)
kappa_projected <- kappa * retained
replication <- qnorm(.95)^2 / (2 * c(kappa, kappa_projected))
kappa_common_start <- 3 * c_eq * delta_q^2 * duration / (8 * b^2)
gap_grid <- read.csv("tpb_revision/results/recovery_gap_grid.csv")
gap90 <- subset(gap_grid, start == .9 & time == 6)
additional <- c(retained, replication, kappa_common_start,
                gap90$gap_pp, gap90$limit_equilibrium_error_pp)
digits <- c(3, 2, 2, 2, 2, 2)
reported <- c("0.696", "1.88", "2.70", "1.04", "15.44", "7.72")
stopifnot(mapply(round, additional, digits) == as.numeric(reported))
result <- rbind(result, data.frame(
  quantity = c("nuisance_information_fraction", "specified_pair_records_per_cell_5pct",
               "local_pair_records_per_cell_5pct", "kappa_common_start",
               "gap_pp_start_09_time_6", "midpoint_error_pp_start_09_time_6"),
  value = additional, reported = reported))

source("R/moran_recovery_functions.R")
census <- c(320L, 640L, 1280L, 2560L)
offsets <- c(0, .02, .05)
offset_slopes <- vapply(offsets, function(offset) {
  info <- vapply(census, function(size) {
    fit <- path_fisher(size, p = p, b = b, T = duration, r = r, start_fraction = p + offset)
    efficient(fit$F, 3L)
  }, numeric(1))
  unname(coef(lm(log(info) ~ log(census)))[2])
}, numeric(1))

large_start_means <- vapply(c(0, delta_q), function(q) {
  terminal <- evolve(N, start = round(.9 * N), T = 6, p = p, b = b, q = q, r = r)
  sum((0:N) / N * terminal$prob)
}, numeric(1))
large_start_midpoint <- 50 * abs(diff(large_start_means))
matched <- read.csv("tpb_revision/results/matched_forecast.csv")
complete <- subset(matched, N == 1280L & cultures == 1280L & scheme == "complete")
stopifnot(nrow(complete) == 1L)
large_start_forecast <- large_start_midpoint * complete$rmse_pp / complete$midpoint_pp

values <- c(offset_slopes, large_start_midpoint, large_start_forecast)
reported <- c("-1.01", "-0.98", "-0.76", "7.85", "4.54")
stopifnot(all(round(values, 2) == as.numeric(reported)))
result <- rbind(result, data.frame(
  quantity = c("complete_size_slope_offset_0pp", "complete_size_slope_offset_2pp",
               "complete_size_slope_offset_5pp", "finite_midpoint_start_09_N1280_pp",
               "complete_forecast_start_09_N1280_m1280_pp"),
  value = values, reported = reported))
write.csv(result, output_path, row.names = FALSE)
print(result, digits = 8, row.names = FALSE)
cat("All values match the supplement at their printed precision.\n")
