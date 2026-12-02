rates_general <- function(N, p = 0.5, a = 0, b = -1.2, q = 0, d = 0, r = 1, gamma = 0) {
    stopifnot(length(N) == 1L, is.finite(N), N >= 1, N == floor(N))
    f <- (0:N) / N
    x <- f - p
    parent_log_odds <- stats::qlogis(f) + a + b * x + q * x^2 + d * x^3
    z <- stats::plogis(parent_log_odds)
    attempt_rate <- N * r * exp(gamma * x)
    stopifnot(all(is.finite(attempt_rate)), all(attempt_rate >= 0))
    list(plus = attempt_rate * z * (1 - f),
         minus = attempt_rate * stats::plogis(-parent_log_odds) * f,
         z = z, f = f, x = x)
}

Q_general <- function(N, ...) {
    rates <- rates_general(N, ...)
    rows <- seq_len(N)
    generator <- diag(-rates$plus - rates$minus)
    generator[cbind(rows, rows + 1L)] <- rates$plus[rows]
    generator[cbind(rows + 1L, rows)] <- rates$minus[rows + 1L]
    generator
}

evolve <- function(N, start = NULL, T, ..., initial = NULL) {
    rates <- rates_general(N, ...)
    stopifnot(length(T) == 1L, is.finite(T), T >= 0)
    if (is.null(initial)) {
        stopifnot(length(start) == 1L, start >= 0, start <= N, start == floor(start))
        initial <- numeric(N + 1L)
        initial[start + 1L] <- 1
    }
    stopifnot(length(initial) == N + 1L, all(initial >= 0), abs(sum(initial) - 1) < 1e-12)
    leaving <- rates$plus + rates$minus
    rate <- max(leaving)
    if (T == 0 || rate == 0) {
        return(list(prob = initial, occ = T * initial))
    }

    pieces <- max(1, ceiling(rate * T / 25))
    interval <- T / pieces
    steps <- 0:(stats::qpois(1 - 1e-14, rate * interval) + 8L)
    weights <- stats::dpois(steps, rate * interval)
    occupation_weights <- stats::ppois(steps, rate * interval, lower.tail = FALSE) / rate
    stay <- 1 - leaving / rate
    rows <- seq_len(N)
    up <- rates$plus[rows] / rate
    down <- rates$minus[-1L] / rate

    prob <- initial
    occ <- numeric(N + 1L)
    for (piece in seq_len(pieces)) {
        state <- prob
        prob <- weights[1L] * state
        occ <- occ + occupation_weights[1L] * state
        for (step in seq_along(steps)[-1L]) {
            next_state <- stay * state
            next_state[-1L] <- next_state[-1L] + up * state[rows]
            next_state[rows] <- next_state[rows] + down * state[-1L]
            state <- next_state
            prob <- prob + weights[step] * state
            occ <- occ + occupation_weights[step] * state
        }
    }
    stopifnot(abs(sum(prob) - 1) < 1e-10, abs(sum(occ) - T) < 1e-9, min(prob) > -1e-13)
    list(prob = prob, occ = occ)
}

mean_recovery <- function(N, start_count, time, ...) {
    distribution <- evolve(N, start_count, time, ...)$prob
    sum(distribution * (0:N) / N)
}

visit_log_likelihood <- function(N, start_count, times, observation_weights, ...) {
    stopifnot(length(times) > 0L, all(is.finite(times)), times[1L] > 0,
              all(diff(times) > 0), length(observation_weights) == length(times),
              length(start_count) == 1L, start_count >= 0, start_count <= N,
              start_count == floor(start_count))
    prob <- numeric(N + 1L)
    prob[start_count + 1L] <- 1
    log_likelihood <- 0
    intervals <- diff(c(0, times))
    for (visit in seq_along(times)) {
        weights <- observation_weights[[visit]]
        stopifnot(length(weights) == N + 1L, all(weights >= 0 & weights <= 1))
        predicted <- evolve(N, T = intervals[visit], initial = prob, ...)$prob
        prob <- predicted * weights
        mass <- sum(prob)
        if (mass == 0) {
            return(-Inf)
        }
        log_likelihood <- log_likelihood + log(mass)
        prob <- prob / mass
    }
    log_likelihood
}

recovery_path_kl <- function(N, start_count, time, reference = list(), alternative = list(q = 2)) {
    from <- do.call(rates_general, c(list(N = N), reference))
    to <- do.call(rates_general, c(list(N = N), alternative))
    occupation <- do.call(evolve, c(list(N = N, start = start_count, T = time), reference))$occ
    cost <- numeric(N + 1L)
    for (direction in c("plus", "minus")) {
        old_rate <- from[[direction]]
        new_rate <- to[[direction]]
        positive <- old_rate > 0 & new_rate > 0
        old <- old_rate[positive]
        new <- new_rate[positive]
        log_ratio <- log(new) - log(old)
        divergence <- new - old - old * log_ratio
        close <- abs(log_ratio) < 0.5
        divergence[close] <- old[close] * (expm1(log_ratio[close]) - log_ratio[close])
        cost[positive] <- cost[positive] + divergence
        cost[old_rate == 0] <- cost[old_rate == 0] + new_rate[old_rate == 0]
        cost[old_rate > 0 & new_rate == 0] <- Inf
    }
    visited <- occupation > 0
    sum(occupation[visited] * cost[visited])
}

efficient <- function(F, j, nuisance = setdiff(seq_len(nrow(F)), j)) {
    if (!length(nuisance)) {
        return(F[j, j])
    }
    decomposition <- eigen(F[nuisance, nuisance, drop = FALSE], symmetric = TRUE)
    cutoff <- .Machine$double.eps * length(nuisance) * max(abs(decomposition$values))
    identified <- decomposition$values > cutoff
    coordinates <- crossprod(decomposition$vectors[, identified, drop = FALSE], F[nuisance, j])
    max(0, F[j, j] - sum(coordinates^2 / decomposition$values[identified]))
}

path_fisher <- function(N, p = 0.5, b = -1.2, T = 8, q = 0, gamma = 0, r = 1, start_fraction = p) {
    stopifnot(length(start_fraction) == 1L, start_fraction >= 0, start_fraction <= 1)
    rates <- rates_general(N, p = p, b = b, q = q, gamma = gamma, r = r)
    evolution <- evolve(N, round(N * start_fraction), T, p = p, b = b, q = q, gamma = gamma, r = r)
    up_score <- 1 - rates$z
    down_score <- -rates$z
    basis <- cbind(1, rates$x, rates$x^2)
    mass_up <- evolution$occ * rates$plus
    mass_down <- evolution$occ * rates$minus
    known_weight <- mass_up * up_score^2 + mass_down * down_score^2
    up <- unname(cbind(up_score, up_score * rates$x, 1, rates$x))
    down <- unname(cbind(down_score, down_score * rates$x, 1, rates$x))
    total <- rates$plus + rates$minus
    active <- total > 0
    direction_weight <- numeric(N + 1L)
    direction_weight[active] <- mass_up[active] * rates$minus[active] / total[active]
    list(F = crossprod(basis, known_weight * basis),
         Ft = crossprod(up, mass_up * up) + crossprod(down, mass_down * down),
         e = evolution,
         F_direction = crossprod(basis, direction_weight * basis))
}

Vints <- function(p, b, T = 8, r = 1) {
    stopifnot(p > 0, p < 1, b < 0, T >= 0, r > 0)
    lambda <- -r * p * (1 - p) * b
    h <- -expm1(-2 * lambda * T) / (2 * lambda)
    V <- (T - h) / (-b)
    V2 <- (T - 2 * h - expm1(-4 * lambda * T) / (4 * lambda)) / b^2
    c(V = V, V2 = V2, lambda = lambda)
}

mean_absorption <- function(N, start, p = 0.5, b = -1.2, r = 1) {
    stopifnot(length(start) == 1L, start >= 0, start <= N, start == floor(start))
    rates <- rates_general(N, p = p, b = b, r = r)
    if (start == 0 || start == N) {
        return(0)
    }
    if (r == 0) {
        return(Inf)
    }
    interior <- seq_len(N - 1L)
    log_scale <- c(0, cumsum(-b * rates$x[interior + 1L]))
    log_add <- function(x, y) max(x, y) + log1p(exp(-abs(x - y)))
    left <- c(-Inf, Reduce(log_add, log_scale, accumulate = TRUE))
    right <- c(rev(Reduce(log_add, rev(log_scale), accumulate = TRUE)), -Inf)
    log_green <- left[pmin(start, interior) + 1L] + right[pmax(start, interior) + 1L] - left[N + 1L]
    log_terms <- log_green - log(rates$minus[interior + 1L]) - log_scale[interior]
    exp(Reduce(log_add, log_terms))
}

kernel_derivatives <- function(N, t, theta = c(0, -1.2), p0 = 0.5, r = 1) {
    stopifnot(length(theta) == 2L, all(is.finite(theta)), length(t) == 1L, is.finite(t), t >= 0)
    generator <- Q_general(N, p = p0, a = theta[1L], b = theta[2L], r = r)
    rates <- rates_general(N, p = p0, a = theta[1L], b = theta[2L], r = r)
    n <- N + 1L
    first <- seq_len(n)
    second <- n + first
    rows <- seq_len(N)
    block <- matrix(0, 2L * n, 2L * n)
    block[first, first] <- generator
    block[second, second] <- generator
    derivatives <- vector("list", 2L)
    basis <- cbind(1, rates$x)
    for (j in seq_len(2L)) {
        up <- rates$plus * (1 - rates$z) * basis[, j]
        down <- -rates$minus * rates$z * basis[, j]
        change <- diag(-up - down)
        change[cbind(rows, rows + 1L)] <- up[rows]
        change[cbind(rows + 1L, rows)] <- down[rows + 1L]
        block[first, second] <- change
        exponential <- as.matrix(expm::expm(t * block))
        if (j == 1L) {
            kernel <- exponential[first, first]
        }
        derivatives[[j]] <- exponential[first, second]
    }
    stopifnot(max(abs(rowSums(kernel) - 1)) < 1e-10,
              all(vapply(derivatives, function(M) max(abs(rowSums(M))), 0) < 1e-9))
    list(K = kernel, dK = derivatives)
}

observation_information_exact <- function(N, D, starts, times, theta = c(0, -1.2), p0 = 0.5, r = 1) {
    stopifnot(length(times) == 2L, times[1L] > 0, diff(times) > 0,
              all(starts >= 0 & starts <= 1))
    if (length(D) == 1L) {
        D <- rep(D, 2L)
    }
    stopifnot(length(D) == 2L, all(D > 0), all(D == floor(D)))
    emission <- function(depth) {
        vapply(0:depth, function(reads) stats::dbinom(reads, depth, (0:N) / (2 * N)), numeric(N + 1L))
    }
    first <- emission(D[1L])
    second <- emission(D[2L])
    one <- kernel_derivatives(N, times[1L], theta, p0, r)
    two <- kernel_derivatives(N, diff(times), theta, p0, r)
    second_read <- two$K %*% second
    second_gradient <- lapply(two$dK, function(dK) dK %*% second)
    lapply(starts, function(fraction) {
        k <- round(N * fraction) + 1L
        probability <- as.vector(crossprod(first, one$K[k, ] * second_read))
        gradient <- vapply(seq_len(2L), function(j) {
            change <- one$dK[[j]][k, ] * second_read + one$K[k, ] * second_gradient[[j]]
            as.vector(crossprod(first, change))
        }, numeric(length(probability)))
        stopifnot(min(probability) > -1e-12, abs(sum(probability) - 1) < 1e-10,
                  max(abs(colSums(gradient))) < 1e-8)
        support <- probability > 0
        crossprod(gradient[support, , drop = FALSE] / sqrt(probability[support]))
    })
}

recovery_gradient_exact <- function(N, start, time, theta = c(0, -1.2), p0 = 0.5, r = 1) {
    stopifnot(length(start) == 1L, start >= 0, start <= 1)
    transitions <- kernel_derivatives(N, time, theta, p0, r)
    vapply(transitions$dK, function(dK) sum(dK[round(N * start) + 1L, ] * (0:N) / N), 0)
}

design_bound <- function(w, Fs, gradient, cultures = 1) {
    stopifnot(length(w) == length(Fs), all(w >= 0), abs(sum(w) - 1) < 1e-10, cultures > 0)
    information <- Reduce(`+`, Map(function(weight, F) weight * F, w, Fs))
    v <- solve(information, gradient)
    variance <- sum(gradient * v)
    scores <- vapply(Fs, function(F) sum(v * (F %*% v)), 0)
    maximum <- max(c(variance, scores))
    list(phi = variance, gap = if (variance == 0) 0 else maximum / variance - 1,
         lower_bound = if (maximum == 0) 0 else variance^2 / (cultures * maximum),
         feasible_upper = variance / cultures, max_directional_score = maximum)
}

predict_fraction <- function(anchor, elapsed, rho, shape, center, period = 6) {
    link <- switch(shape, fraction = identity, logit = stats::qlogis,
                   cloglog = function(x) log(-log1p(-x)), reflected = function(x) -log(-log(x)))
    inverse <- switch(shape, fraction = identity, logit = stats::plogis,
                      cloglog = function(x) -expm1(-exp(x)), reflected = function(x) exp(-exp(-x)))
    inverse(link(center) + rho^(elapsed / period) * (link(anchor) - link(center)))
}

fit_retention <- function(z, center, period = 6, shape = "logit") {
    loss <- function(rho) {
        fitted <- predict_fraction(z$anchor, z$elapsed, rho, shape, center, period)
        mean((z$fraction - fitted)^2)
    }
    grid <- seq(0, 1, length.out = 101)
    errors <- vapply(grid, loss, numeric(1))
    minima <- which(errors[2:100] <= errors[1:99] & errors[2:100] <= errors[3:101]) + 1L
    candidates <- c(0, 1, vapply(minima, function(j) {
        stats::optimize(loss, grid[c(j - 1L, j + 1L)], tol = 1e-10)$minimum
    }, numeric(1)))
    candidates[which.min(vapply(candidates, loss, numeric(1)))]
}
