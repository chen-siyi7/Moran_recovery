source("R/setup.R")
plan <- list(N = c(80, 320, 1280, 5120), a = c(0, 0.5, 1, 2), p = 0.5, slope = -1.2, T = 8,
    r = 1)
p <- plan$p
b <- plan$slope
T <- plan$T
r <- plan$r
lambda <- -r * p * (1 - p) * b
c <- r * p * (1 - p) * ((1 - p)^2 + p^2)
A <- -expm1(-2 * lambda * T)/(2 * lambda)
B <- -expm1(-lambda * T)/lambda
base <- equilibrium_limit(p, b, T, r)
rows <- list()
i <- 0L
for (N in plan$N) for (a in plan$a) {
    k <- round(N * p + a * sqrt(N))
    realized_a <- sqrt(N) * (k/N - p)
    actual <- path_information(N, k, c(-p * b, b), T)$efficient_slope_information
    predicted <- base + c * realized_a^2 * (A - B^2/T)
    i <- i + 1L
    rows[[i]] <- data.frame(N = N, a = a, realized_a = realized_a, start = k/N, information = actual,
        predicted = predicted, regime = "known start")
    cat("Near equilibrium", N, a, actual, predicted, "\n")
}

for (N in plan$N) {
    init <- dbinom(0:N, N, p)
    occ <- occupation(N, c(-p * b, b), T, init)$occupation
    f <- (0:N)/N
    w <- occ * N * rate_densities(f, c(-p * b, b))$weight
    mean <- sum(w * f)/sum(w)
    actual <- sum(w * (f - mean)^2)
    predicted <- base + c * p * (1 - p) * A
    i <- i + 1L
    rows[[i]] <- data.frame(N = N, a = 0, realized_a = 0, start = p, information = actual,
        predicted = predicted, regime = "random observed start")
    cat("Random start", N, actual, predicted, "\n")
}

rows <- do.call(rbind, rows)
last <- rows[rows$N == max(plan$N), ]
relative <- abs(last$information - last$predicted)/last$predicted
stopifnot(max(relative) < 0.02, abs(A - B^2/T) > 0)
check <- list(largest_N = max(plan$N), maximum_relative_difference_at_largest_N = max(relative),
    zero_offset_recovers_original_limit = TRUE, random_start_limit = base + c * p * (1 - p) *
        A)
save_result(list(plan = plan, summary = rows, A = A, B = B, c = c, J = base, checks = check),
    "near_equilibrium")
