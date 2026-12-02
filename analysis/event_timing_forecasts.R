args <- commandArgs(trailingOnly = TRUE)
trials <- if (length(args)) as.integer(args[1L]) else 2048L
workers <- if (length(args) >= 2L) as.integer(args[2L]) else 8L
destination <- if (length(args) >= 3L) args[3L] else "tpb_revision/results"
stopifnot(trials >= 2L, workers >= 1L)
dir.create(destination, recursive = TRUE, showWarnings = FALSE)

source("R/moran_recovery_functions.R")
Rcpp::sourceCpp("tpb_revision/analysis/matched_forecast.cpp")

N <- 320L
sample_size <- N
horizon <- 8
seed <- 1212026L

benchmark <- function(center) {
  laws <- lapply(c(0, 2), function(q) rates_general(N, p = center, q = q))
  initial <- as.integer(round(N * center))
  event_budget <- as.integer(round(2 * N * center * (1 - center) * horizon))
  recovery_start <- as.integer(round(N * (center + .2)))
  means <- vapply(c(0, 2), function(q) {
    f <- (0:N)/N
    sum(f * evolve(N, recovery_start, 6, p = center, q = q)$prob)
  }, numeric(1))
  gap <- 100 * abs(diff(means))
  interior <- 2:N
  exit <- lapply(laws, function(law) law$plus + law$minus)
  up <- Map(function(law, rate) law$plus[interior] / rate[interior], laws, exit)
  down <- Map(function(law, rate) law$minus[interior] / rate[interior], laws, exit)
  affinity_up <- sqrt(up[[1L]] * up[[2L]])
  affinity_down <- sqrt(down[[1L]] * down[[2L]])
  waiting_affinity <- 2 * sqrt(exit[[1L]][interior] * exit[[2L]][interior]) /
    (exit[[1L]][interior] + exit[[2L]][interior])
  directions <- timed <- rep(1, N + 1L)
  duration <- list(numeric(N + 1L), numeric(N + 1L))
  absorbed <- list(as.numeric(0:N %in% c(0, N)), as.numeric(0:N %in% c(0, N)))
  for (event in seq_len(event_budget)) {
    directions[interior] <- affinity_up * directions[interior + 1L] +
      affinity_down * directions[interior - 1L]
    timed[interior] <- waiting_affinity * (affinity_up * timed[interior + 1L] +
      affinity_down * timed[interior - 1L])
    for (law in 1:2) {
      duration[[law]][interior] <- 1/exit[[law]][interior] +
        up[[law]] * duration[[law]][interior + 1L] + down[[law]] * duration[[law]][interior - 1L]
      absorbed[[law]][interior] <- up[[law]] * absorbed[[law]][interior + 1L] +
        down[[law]] * absorbed[[law]][interior - 1L]
    }
  }
  row <- initial + 1L
  affinity <- c(directions[row], timed[row])
  stopifnot(0 < affinity[2L], affinity[2L] <= affinity[1L], affinity[1L] < 1)
  score <- fixed_jump_forecast_draws(laws[[1L]]$plus, laws[[1L]]$minus,
                                    laws[[2L]]$plus, laws[[2L]]$minus, initial,
                                    event_budget, sample_size, trials, workers, seed)
  stopifnot(all(is.finite(score)), all(score >= 0))
  average <- colMeans(score)
  mcse <- function(x) sd(x)/sqrt(length(x))
  mse <- average[c(2L, 5L)]
  test_benefit <- score[, 1L] - score[, 4L]
  rmse_benefit <- gap/2 * (score[, 2L] / sqrt(mse[1L]) - score[, 5L] / sqrt(mse[2L]))
  mass <- average[c(3L, 6L)]
  stopifnot(all(abs(mass - 1) < 6 * apply(score[, c(3L, 6L), drop = FALSE], 2, mcse)))
  data.frame(
    equilibrium = center, census = N, cultures = sample_size, trials = trials, seed = seed,
    event_budget = event_budget, mean_duration_affine = duration[[1L]][row],
    mean_duration_quadratic = duration[[2L]][row], loss_affine = absorbed[[1L]][row],
    loss_quadratic = absorbed[[2L]][row], midpoint_pp = gap/2,
    direction_affinity = affinity[1L], timed_affinity = affinity[2L],
    direction_test_error = average[1L], timed_test_error = average[4L],
    test_error_difference = mean(test_benefit), test_error_difference_mcse = mcse(test_benefit),
    direction_rmse_pp = gap * sqrt(mse[1L]), timed_rmse_pp = gap * sqrt(mse[2L]),
    rmse_difference_pp = gap * diff(rev(sqrt(mse))), rmse_difference_mcse_pp = mcse(rmse_benefit)
  )
}

results <- do.call(rbind, lapply(c(.2, .5), benchmark))
write.csv(results, file.path(destination, "event_timing_forecasts.csv"), row.names = FALSE)
print(results, row.names = FALSE, digits = 5)
