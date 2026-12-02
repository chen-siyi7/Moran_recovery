source("R/moran_recovery_functions.R")

N <- 80L
fraction <- (0:N)/N
target_index <- round(.7*N) + 1L
results_dir <- "tpb_revision/results"
designs <- read.csv(file.path(results_dir, "design_allocations.csv"))
read_splits <- read.csv(file.path(results_dir, "read_allocation_counts.csv"))
layouts <- list(
  four_mixtures = subset(designs, design == "four_mixtures" & cultures > 0),
  selected_balanced = subset(designs, design == "optimized" & cultures > 0),
  selected_late = subset(read_splits, t1 == 4 & reads_first == 10 & cultures > 0)
)
reads <- list(c(40L, 40L), c(40L, 40L), c(10L, 70L))
stopifnot(vapply(layouts, function(plan) sum(plan$cultures), numeric(1)) == 48L)

kernel <- function(t, ...) {
  transition <- as.matrix(expm::expm(t*Q_general(N, ...)))
  stopifnot(max(abs(rowSums(transition)-1)) < 1e-10, min(transition) > -1e-12)
  pmax(transition, 0)
}
emission <- function(depth) vapply(0:depth, function(y) dbinom(y, depth, fraction/2), numeric(N+1L))
weights <- c(1/6, 2/3, 1/6)
static_law <- function(weight = 1, ...) {
  list(weight = weight, transition = function(time) kernel(time, ...),
       after_first_visit = function(first, last) kernel(last - first, ...))
}
shifted_law <- function(offset) {
  list(weight = 1, transition = function(time) kernel(2) %*% kernel(time - 2, a = offset),
       after_first_visit = function(first, last) kernel(last - first, a = offset))
}
experiments <- list(
  affine = list(static_law()),
  curved = list(static_law(q = 2)),
  heterogeneous_baseline = Map(function(w, a) static_law(w, a = a),
                               weights, c(-sqrt(3), 0, sqrt(3))*.3),
  heterogeneous_turnover = list(static_law(.5, r = .65), static_law(.5, r = 1.35)),
  composition_dependent_turnover = list(static_law(gamma = 1.5)),
  environment_changes = list(shifted_law(.3))
)
average <- function(laws, get_value) {
  Reduce("+", lapply(laws, function(law) law$weight * get_value(law)))
}
joint_reads <- function(start, first, between, emit_first, emit_last) {
  past <- first[round(N*start)+1L, ]
  probability <- as.vector(crossprod(emit_first, past * (between %*% emit_last)))
  stopifnot(abs(sum(probability)-1) < 1e-10, min(probability) > 0)
  probability
}

compare_designs <- function(mechanism) {
  laws <- experiments[[mechanism]]
  target <- average(laws, function(law) sum(law$transition(6)[target_index, ] * fraction))
  fit_rows <- lapply(seq_along(layouts), function(i) {
    plan <- layouts[[i]]
    E1 <- emission(reads[[i]][1L])
    E2 <- emission(reads[[i]][2L])
    true_prob <- average(laws, function(law) {
      first <- law$transition(4)
      between <- law$after_first_visit(4, 8)
      vapply(plan$start, joint_reads, numeric(ncol(E1)*ncol(E2)),
             first = first, between = between, emit_first = E1, emit_last = E2)
    })
    loss <- function(theta) {
      fitted <- kernel(4, a = theta[1L], b = theta[2L])
      probabilities <- vapply(plan$start, joint_reads, numeric(nrow(true_prob)),
                              first = fitted, between = fitted, emit_first = E1, emit_last = E2)
      sum(plan$cultures * colSums(true_prob * (log(true_prob) - log(probabilities))))/48
    }
    solutions <- lapply(list(c(0,-1.2), c(.1,-.5), c(-.1,-2.4)), function(start) {
      optim(start, loss, method = "L-BFGS-B", lower = c(-1.5,-8), upper = c(1.5,2),
            control = list(factr = 1e5, pgtol = 1e-8, ndeps = c(2e-5,2e-5)))
    })
    objectives <- vapply(solutions, function(fit) fit$value, numeric(1))
    stopifnot(diff(range(objectives)) < 1e-8)
    converged <- vapply(solutions, function(fit) fit$convergence == 0L, logical(1))
    stopifnot(any(converged))
    best <- solutions[[which.min(ifelse(converged, objectives, Inf))]]
    stopifnot(all(best$par > c(-1.5,-8)+1e-5), all(best$par < c(1.5,2)-1e-5))
    prediction <- sum(kernel(6, a = best$par[1L], b = best$par[2L])[target_index, ] * fraction)
    data.frame(mechanism = mechanism, layout = names(layouts)[i],
               target = target, prediction = prediction, a = best$par[1L], b = best$par[2L],
               divergence = best$value, bias_pp = 100*(prediction - target))
  })
  interp <- average(laws, function(law) {
    indices <- round(N*c(.65,.75))+1L
    mean(vapply(c(5, 7), function(time) mean(law$transition(time)[indices, ] %*% fraction), numeric(1)))
  })
  fit_rows[[length(fit_rows)+1L]] <- data.frame(mechanism = mechanism, layout = "interpolation",
                                              target = target, prediction = interp, a = NA, b = NA,
                                              divergence = NA, bias_pp = 100*(interp - target))
  do.call(rbind, fit_rows)
}

design_results <- do.call(rbind, lapply(names(experiments), compare_designs))
stopifnot(max(abs(subset(design_results, mechanism == "affine" & layout != "interpolation")$bias_pp)) < .01)
baseline <- read.csv(file.path(results_dir, "forecast_interpolation.csv"))
baseline <- subset(baseline, lower_start == .65 & upper_start == .75 & first_visit == 5 & q %in% c(0, 2))
stopifnot(max(abs(subset(design_results, mechanism %in% c("affine", "curved") &
                          layout == "interpolation")$bias_pp - baseline$bias_pp)) < 1e-8)
write.csv(design_results, "tpb_revision/results/design_robustness.csv", row.names = FALSE)

windows <- expand.grid(census = c(80L, 320L), center = c(.1, .5),
                       fitness_slope = c(-.6, -1.2), return_times = c(1, 2))
windows$duration <- with(windows, return_times / (-fitness_slope*center*(1-center)))
windows$loss <- mapply(function(size, center, slope, duration) {
  terminal <- evolve(size, start = round(size*center), T = duration, p = center, b = slope)$prob
  sum(terminal[c(1L, size+1L)])
}, windows$census, windows$center, windows$fitness_slope, windows$duration)
stopifnot(all(windows$loss >= 0), all(windows$loss <= 1),
          all(windows$loss[windows$return_times == 2] >= windows$loss[windows$return_times == 1]))
write.csv(windows, "tpb_revision/results/type_loss_windows.csv", row.names = FALSE)
print(design_results, row.names = FALSE, digits = 5)
print(windows, row.names = FALSE, digits = 5)
