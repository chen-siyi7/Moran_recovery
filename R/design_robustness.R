design_emission <- function(N, D, kappa = Inf) {
    p <- (0:N)/(2 * N)
    if (is.infinite(kappa))
        return(vapply(0:D, function(y) dbinom(y, D, p), numeric(N + 1)))
    vapply(0:D, function(y) {
        out <- numeric(N + 1)
        inside <- p > 0 & p < 1
        out[inside] <- exp(lchoose(D, y) + lbeta(y + kappa * p[inside], D - y + kappa * (1 -
            p[inside])) - lbeta(kappa * p[inside], kappa * (1 - p[inside])))
        out[p == 0] <- as.numeric(y == 0)
        out[p == 1] <- as.numeric(y == D)
        out
    }, numeric(N + 1))
}

robust_joint <- function(N, f, beta, T, D, r = 1, kappa = Inf, random_start = FALSE, tau = 0) {
    E <- design_emission(N, D, kappa)
    initial <- if (random_start)
        dbinom(0:N, N, f)
    else replace(numeric(N + 1), round(N * f) + 1, 1)
    nodes <- if (tau == 0)
        0
    else sqrt(3) * tau * c(-1, 0, 1)
    weights <- if (tau == 0)
        1
    else c(1/6, 2/3, 1/6)
    joint <- matrix(0, D + 1, D + 1)
    for (j in seq_along(nodes)) {
        b <- beta + c(nodes[j], 0)
        K <- design_kernel(N, b, T/2, r)
        joint <- joint + weights[j] * crossprod(E, as.vector(initial %*% K) * (K %*% E))
    }
    stopifnot(min(joint) >= -1e-13, abs(sum(joint) - 1) < 5e-10)
    joint
}

robust_information <- function(design, beta, T, scenario, step = 5e-05) {
    nf <- length(design$f)
    unknown_r <- isTRUE(scenario$unknown_r)
    unknown_f <- isTRUE(scenario$unknown_f)
    unknown_tau <- isTRUE(scenario$unknown_tau)
    calibration_cells <- if (!is.null(scenario$calibration_total))
        scenario$calibration_total/nf
    else scenario$calibration_cells
    size <- 2 + as.integer(unknown_r) + as.integer(unknown_tau) + nf * as.integer(unknown_f)
    fisher <- matrix(0, size, size)
    probability_errors <- numeric(nf)
    for (j in seq_len(nf)) {
        theta <- c(beta, 0, design$f[j], if (scenario$tau > 0) log(scenario$tau) else 0)
        which <- c(1, 2, if (unknown_r) 3, if (unknown_tau) 5, if (unknown_f) 4)
        fun <- function(t) as.vector(robust_joint(design$N, t[4], t[1:2], T, design$D, exp(t[3]),
            scenario$kappa, scenario$random_start, if (unknown_tau)
                exp(t[5])
            else scenario$tau))
        prob <- fun(theta)
        gradient <- vapply(which, function(k) {
            a <- b <- theta
            a[k] <- a[k] + step
            b[k] <- b[k] - step
            (fun(a) - fun(b))/(2 * step)
        }, numeric(length(prob)))
        keep <- prob > 1e-280
        stopifnot(max(abs(colSums(gradient))) < 2e-06)
        w <- gradient[keep, , drop = FALSE]/sqrt(prob[keep])
        block <- crossprod(w)
        indices <- c(1, 2, if (unknown_r) 3, if (unknown_tau) (3 + as.integer(unknown_r)),
            if (unknown_f) (2 + as.integer(unknown_r) + as.integer(unknown_tau) + j))
        fisher[indices, indices] <- fisher[indices, indices] + block
        if (unknown_f) {
            ii <- tail(indices, 1)
            fisher[ii, ii] <- fisher[ii, ii] + calibration_cells/(design$f[j] * (1 - design$f[j]))
        }
        probability_errors[j] <- abs(sum(prob) - 1)
    }
    nuisance <- setdiff(seq_len(size), 2)
    B <- fisher[nuisance, nuisance, drop = FALSE]
    eig <- eigen(B, symmetric = TRUE)
    keep <- eig$values > max(eig$values) * 1e-12
    inv <- eig$vectors[, keep, drop = FALSE] %*% (t(eig$vectors[, keep, drop = FALSE])/eig$values[keep])
    value <- fisher[2, 2] - as.numeric(fisher[2, nuisance, drop = FALSE] %*% inv %*% fisher[nuisance,
        2, drop = FALSE])
    stopifnot(value >= -1e-07)
    list(information = max(value, 0), fisher = fisher, maximum_probability_error = max(probability_errors))
}

