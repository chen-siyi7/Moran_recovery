rate_densities <- function(f, beta, r = 1) {
    rho <- exp(beta[1] + beta[2] * f)
    den <- 1 - f + f * rho
    a <- r * f * (1 - f) * rho/den
    b <- r * f * (1 - f)/den
    z <- f * rho/den
    list(plus = a, minus = b, weight = a * (1 - z)^2 + b * z^2)
}

generator <- function(N, beta, r = 1) {
    f <- (0:N)/N
    rates <- rate_densities(f, beta, r)
    q <- diag(-N * (rates$plus + rates$minus))
    q[cbind(1:N, 2:(N + 1))] <- N * rates$plus[1:N]
    q[cbind(2:(N + 1), 1:N)] <- N * rates$minus[2:(N + 1)]
    q
}

kernel <- function(N, beta, t, r = 1) as.matrix(expm::expm(t * generator(N, beta, r)))
power_ceiling <- function(budget, alpha = 0.05) {
    if (budget <= 0)
        return(alpha)
    if (budget >= log(1/alpha))
        return(1)
    uniroot(function(x) x * log(x/alpha) + (1 - x) * log((1 - x)/(1 - alpha)) - budget, c(alpha,
        1 - 1e-14), tol = 1e-13)$root
}

occupation <- function(N, beta, horizon, initial, r = 1, tolerance = 1e-14) {
    rates <- rate_densities((0:N)/N, beta, r)
    a <- N * rates$plus
    b <- N * rates$minus
    rate <- max(a + b)
    if (rate == 0)
        return(list(probability = initial, occupation = horizon * initial))
    pieces <- max(1, ceiling(rate * horizon/30))
    gap <- horizon/pieces
    mu <- rate * gap
    M <- qpois(1 - tolerance, mu) + 8L
    w <- dpois(0:M, mu)
    integral_w <- ppois(0:M, mu, lower.tail = FALSE)/rate
    advance <- function(v) {
        ans <- (1 - (a + b)/rate) * v
        ans[-1] <- ans[-1] + a[-length(a)]/rate * v[-length(v)]
        ans[-length(ans)] <- ans[-length(ans)] + b[-1]/rate * v[-1]
        ans
    }
    prob <- initial
    occ <- numeric(N + 1)
    for (piece in seq_len(pieces)) {
        v <- prob
        p <- w[1] * v
        o <- integral_w[1] * v
        for (j in 2:length(w)) {
            v <- advance(v)
            p <- p + w[j] * v
            o <- o + integral_w[j] * v
        }
        prob <- p
        occ <- occ + o
    }
    list(probability = prob, occupation = occ)
}

path_information <- function(N, start, beta, horizon, comparator = NULL, r = 1) {
    initial <- numeric(N + 1)
    initial[start + 1] <- 1
    evolved <- occupation(N, beta, horizon, initial, r)
    f <- (0:N)/N
    rates <- rate_densities(f, beta, r)
    mass <- evolved$occupation * N * rates$weight
    W <- sum(mass)
    mean_f <- sum(mass * f)/W
    info <- sum(mass * (f - mean_f)^2)
    ans <- list(efficient_slope_information = info, total_weight = W, weighted_mean_frequency = mean_f,
        known_intercept_slope_information = sum(mass * f^2), path_fisher = matrix(c(W, sum(mass *
            f), sum(mass * f), sum(mass * f * f)), 2), terminal_probability_mass = sum(evolved$probability),
        integrated_probability_mass = sum(evolved$occupation), occupation_times = evolved$occupation)
    if (!is.null(comparator)) {
        other <- rate_densities(f, comparator, r)
        cost <- numeric(N + 1)
        for (key in c("plus", "minus")) {
            u <- log(other[[key]][2:N]/rates[[key]][2:N])
            cost[2:N] <- cost[2:N] + N * rates[[key]][2:N] * (expm1(u) - u)
        }
        delta <- abs(comparator[1] - beta[1] + (comparator[2] - beta[2]) * f)
        ans$path_kl <- sum(evolved$occupation * cost)
        ans$occupation_bound <- sum(evolved$occupation * N * (rates$plus + rates$minus) * (expm1(delta) -
            delta))
        ans$path_power_ceiling <- power_ceiling(ans$path_kl)
    }
    ans
}

equilibrium_limit <- function(p, slope, T, r = 1) {
    decay <- -r * p * (1 - p) * slope
    r * p * (1 - p) * ((1 - p)^2 + p^2)/(-slope) * (T + expm1(-2 * decay * T)/(2 * decay))
}

deterministic_limit <- function(f0, beta, T, r = 1) {
    rhs <- function(t, y, p) {
        a <- rate_densities(y[1], beta, r)
        list(c(a$plus - a$minus, a$weight, a$weight * y[1], a$weight * y[1]^2))
    }
    y <- tail(deSolve::ode(c(f0, 0, 0, 0), c(0, T), rhs, NULL, rtol = 1e-11, atol = 1e-13,
        method = "ode45"), 1)[1, -1]
    list(efficient_information_per_cell = unname(y[4] - y[3]^2/y[2]), total_weight_per_cell = unname(y[2]),
        terminal_deterministic_fraction = unname(y[1]))
}

equilibrium_kl_limit <- function(p, durations, slopes, comparator = NULL, r = 1) {
    g <- 2 * r * p * (1 - p)
    w <- r * p * (1 - p) * ((1 - p)^2 + p * p)
    variance <- 0
    ints <- numeric(length(slopes))
    for (j in seq_along(slopes)) {
        drift <- r * p * (1 - p) * slopes[j]
        t <- durations[j]
        if (abs(drift) < 1e-14) {
            ints[j] <- variance * t + g * t * t/2
            variance <- variance + g * t
        }
        else {
            m <- expm1(2 * drift * t)/(2 * drift)
            ints[j] <- variance * m + g/(2 * drift) * (m - t)
            variance <- exp(2 * drift * t) * variance + g * m
        }
    }
    best <- sum(ints * slopes)/sum(ints)
    if (is.null(comparator))
        comparator <- best
    kl <- 0.5 * w * sum(ints * (slopes - comparator)^2)
    list(path_kl_limit = kl, best_fixed_slope_with_same_equilibrium = best, variance_integrals = ints,
        terminal_fluctuation_variance = variance, limiting_power_ceiling = power_ceiling(kl))
}

matched_kl <- function(N, p, durations, slopes, comparator, r = 1) {
    dist <- numeric(N + 1)
    dist[round(N * p) + 1] <- 1
    divergence <- 0
    f <- (0:N)/N
    for (j in seq_along(slopes)) {
        bp <- c(-p * slopes[j], slopes[j])
        br <- c(-p * comparator, comparator)
        evo <- occupation(N, bp, durations[j], dist, r)
        dist <- evo$probability
        a <- rate_densities(f, bp, r)
        b <- rate_densities(f, br, r)
        cost <- numeric(N + 1)
        for (key in c("plus", "minus")) {
            u <- log(b[[key]][2:N]/a[[key]][2:N])
            cost[2:N] <- cost[2:N] + N * a[[key]][2:N] * (expm1(u) - u)
        }
        divergence <- divergence + sum(evo$occupation * cost)
    }
    list(path_kl = divergence, power_ceiling = power_ceiling(divergence), terminal_probability_mass = sum(dist))
}

component <- function(before, change = NULL, after = before) list(before = before, change = change,
    after = after)
component_kernels <- function(N, times, cpt) {
    previous <- c(0, head(times, -1))
    Map(function(a, b) {
        tc <- cpt$change
        if (is.null(tc) || b <= tc)
            kernel(N, cpt$before, b - a)
        else if (a >= tc)
            kernel(N, cpt$after, b - a)
        else kernel(N, cpt$before, tc - a) %*% kernel(N, cpt$after, b - tc)
    }, previous, times)
}

reference_prefixes <- function(N, start, counts, depths, kernels) {
    p <- matrix(0, nrow(counts), N + 1)
    p[, start + 1] <- 1
    ans <- matrix(0, nrow(counts), ncol(counts))
    for (j in seq_along(kernels)) {
        em <- t(vapply(0:depths[j], function(y) dbinom(y, depths[j], (0:N)/(2 * N)), numeric(N +
            1)))
        p <- (p %*% kernels[[j]]) * em[counts[, j] + 1, , drop = FALSE]
        ans[, j] <- rowSums(p)
    }
    ans
}

observation_distribution <- function(N, start, beta, times, depths) {
    p <- matrix(0, 1, N + 1)
    p[1, start + 1] <- 1
    previous <- 0
    for (j in seq_along(times)) {
        p <- p %*% kernel(N, beta, times[j] - previous)
        em <- t(vapply(0:depths[j], function(y) dbinom(y, depths[j], (0:N)/(2 * N)), numeric(N +
            1)))
        p <- p[rep(seq_len(nrow(p)), each = nrow(em)), , drop = FALSE] * em[rep(seq_len(nrow(em)),
            times = nrow(p)), , drop = FALSE]
        previous <- times[j]
    }
    rowSums(p)
}

