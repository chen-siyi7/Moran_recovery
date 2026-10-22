design_cache <- new.env(parent = emptyenv())
design_kernel <- function(N, beta, gap, r = 1) {
    key <- paste(c(N, format(c(beta, gap, r), digits = 17)), collapse = "_")
    if (!exists(key, design_cache, inherits = FALSE))
        assign(key, kernel(N, beta, gap, r), design_cache)
    get(key, design_cache, inherits = FALSE)
}

design_joint <- function(N, start, beta, times, depth, r = 1) {
    stopifnot(length(times) == 2, times[1] > 0, times[2] > times[1], start >= 0, start <= N,
        depth >= 1)
    K1 <- design_kernel(N, beta, times[1], r)
    K2 <- design_kernel(N, beta, diff(times), r)
    emission <- vapply(0:depth, function(y) dbinom(y, depth, (0:N)/(2 * N)), numeric(N + 1))
    joint <- crossprod(emission, K1[start + 1, ] * (K2 %*% emission))
    stopifnot(min(joint) >= -1e-14, abs(sum(joint) - 1) < 2e-10)
    joint
}

design_fisher <- function(N, start, beta, times, depth, r = 1, step = 1e-04) {
    prob <- as.vector(design_joint(N, start, beta, times, depth, r))
    gradient <- vapply(1:2, function(j) {
        plus <- minus <- beta
        plus[j] <- plus[j] + step
        minus[j] <- minus[j] - step
        as.vector((design_joint(N, start, plus, times, depth, r) - design_joint(N, start, minus,
            times, depth, r))/(2 * step))
    }, numeric(length(prob)))
    keep <- prob > 1e-280
    stopifnot(sum(prob[!keep]) < 1e-12, max(abs(colSums(gradient))) < 1e-06)
    score_weighted <- gradient[keep, , drop = FALSE]/sqrt(prob[keep])
    fisher <- crossprod(score_weighted)
    coefficient <- fisher[1, 2]/fisher[1, 1]
    residual <- score_weighted[, 2] - coefficient * score_weighted[, 1]
    list(fisher = fisher, efficient_information = sum(residual^2), known_intercept_information = fisher[2,
        2], probability_mass = sum(prob), score_sum = max(abs(colSums(gradient))), discarded_mass = sum(prob[!keep]))
}

design_pool <- function(matrices, shared_intercept = TRUE) {
    if (shared_intercept) {
        m <- Reduce(`+`, matrices)
        value <- m[2, 2] - m[1, 2]^2/m[1, 1]
    }
    else value <- sum(vapply(matrices, function(m) m[2, 2] - m[1, 2]^2/m[1, 1], numeric(1)))
    stopifnot(value >= -1e-09)
    max(value, 0)
}

