options(digits = 15)
source("tpb_revision/analysis/figure_style.R")
args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)) args[1L] else "tpb_revision/results"
figure_dir <- if (length(args) >= 2L) args[2L] else "tpb_revision/manuscript"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
grid_path <- file.path(results_dir, "game_plane_curvature.csv")
checks_path <- file.path(results_dir, "game_plane_checks.csv")
figure_path <- file.path(figure_dir, "fig_game_plane.pdf")
r <- 1; duration <- 8; xi_map <- 10 / 9; z95 <- qnorm(.95)

game <- function(gC, gH, xi) {
  wC <- function(f) 1 + xi * (f + (1 - f) * gC)
  wH <- function(f) 1 + xi * f * (1 + gH)
  p <- gC / (gC + gH)
  wbar <- 1 + xi * gC * (1 + gH) / (gC + gH)
  b <- -xi * (gC + gH) / wbar
  dq <- -b * xi * (2 - gC + gH) / (2 * wbar)
  list(p = p, b = b, dq = dq, wbar = wbar,
       eta_Q = function(f) log(wC(f)) - log(wH(f)),
       eta_P = function(f) b * (f - p))
}

kappa_closed <- function(p, b, dq, r = 1, T = duration) {
  R <- r * p * (1 - p); lambda <- -R * b; c_eq <- R * ((1 - p)^2 + p^2)
  3 * c_eq * dq^2 / (8 * b^2) *
    (T - (1 - exp(-2 * lambda * T)) / lambda + (1 - exp(-4 * lambda * T)) / (4 * lambda))
}
kappa_integral <- function(p, b, dq, r = 1, T = duration) {
  R <- r * p * (1 - p); lambda <- -R * b; c_eq <- R * ((1 - p)^2 + p^2)
  v <- function(t) R * (1 - exp(-2 * lambda * t)) / lambda
  3 * c_eq * dq^2 / 8 * integrate(function(t) v(t)^2, 0, T, rel.tol = 1e-12)$value
}
records_per_cell <- function(kappa, error = .05) qnorm(1 - error)^2 / (2 * kappa)

set.seed(20261201)
random_games <- data.frame(gC = runif(20, .05, 4), gH = runif(20, .05, 4), xi = exp(runif(20, -3, 3)))
derivative_error <- max(mapply(function(gC, gH, xi) {
  z <- game(gC, gH, xi); h <- 1e-4
  slope <- (z$eta_Q(z$p + h) - z$eta_Q(z$p - h)) / (2 * h)
  quad <- (z$eta_Q(z$p + h) - 2 * z$eta_Q(z$p) + z$eta_Q(z$p - h)) / (2 * h^2)
  stopifnot(abs(z$eta_Q(z$p)) < 1e-12)
  max(abs(slope / z$b - 1), abs(quad - z$dq))
}, random_games$gC, random_games$gH, random_games$xi))
stopifnot(derivative_error < 1e-6)

stopifnot(abs(kappa_closed(.5, -1.2, 2, 1, 8) - 0.7197104231) < 1e-9)
closed_error <- max(mapply(function(gC, gH, xi) {
  z <- game(gC, gH, xi)
  abs(kappa_closed(z$p, z$b, z$dq) / kappa_integral(z$p, z$b, z$dq) - 1)
}, random_games$gC, random_games$gH, random_games$xi))
stopifnot(closed_error < 1e-9)

h <- 1 / 2
payoff <- c(CC = 1 + (h - .6) / 2, CH = 1 - (h - .6) / 2, HC = 1 + (h + .6) / 2, HH = 1 - (h + .6) / 2)
stopifnot(abs(payoff - c(.95, 1.05, 1.55, .45)) < 1e-12)
scale <- payoff[["CC"]] - payoff[["HH"]]
stopifnot(abs((payoff[["CH"]] - payoff[["HH"]]) / scale - 1.2) < 1e-12,
          abs((payoff[["HC"]] - payoff[["CC"]]) / scale - 1.2) < 1e-12,
          abs(scale / payoff[["HH"]] - xi_map) < 1e-12)
s13 <- game(1.2, 1.2, xi_map)
stopifnot(abs(s13$p - .5) < 1e-12, abs(s13$b + 1.2) < 1e-12, abs(s13$dq - .6) < 1e-12)
kappa_s13 <- kappa_closed(s13$p, s13$b, s13$dq)

affinity <- function(N, eta_P, eta_Q, p) {
  rates <- function(eta) {
    f <- (0:N) / N; w <- exp(eta(f)); base <- N * r * f * (1 - f) / (1 - f + f * w)
    list(up = base * w, down = base)
  }
  P <- rates(eta_P); Q <- rates(eta_Q)
  up <- sqrt(P$up * Q$up); down <- sqrt(P$down * Q$down)
  diag_m <- -(P$up + P$down + Q$up + Q$down) / 2
  omega <- max(-diag_m); mean_jumps <- omega * duration
  n_max <- ceiling(mean_jumps + 12 * sqrt(mean_jumps) + 50)
  weights <- dpois(0:n_max, mean_jumps)
  stopifnot(1 - sum(weights) < 1e-13)
  x <- rep(1, N + 1); total <- weights[1] * x
  for (n in seq_len(n_max)) {
    x <- x + (diag_m * x + up * c(x[-1], 0) + down * c(0, x[-length(x)])) / omega
    total <- total + weights[n + 1] * x
  }
  total[floor(N * p + .5 - 1e-12) + 1]
}
finite <- data.frame(N = c(320L, 1280L, 5120L))
finite$N_one_minus_affinity <- vapply(finite$N, function(N) {
  N * (1 - affinity(N, s13$eta_P, s13$eta_Q, s13$p))
}, numeric(1))
stopifnot(all(diff(abs(finite$N_one_minus_affinity - kappa_s13)) < 0),
          abs(tail(finite$N_one_minus_affinity, 1) / kappa_s13 - 1) < .02)

map_at <- function(gC, gH, xi = xi_map) {
  z <- game(gC, gH, xi)
  k <- kappa_closed(z$p, z$b, z$dq)
  data.frame(g_C = gC, g_H = gH, xi = xi, p = z$p, slope_b = z$b, curvature_gap = z$dq,
             kappa = k, records_per_cell_5pct = records_per_cell(k))
}
stored <- do.call(rbind, Map(map_at, rep(seq(.1, 4, .1), times = 40), rep(seq(.1, 4, .1), each = 40)))
write.csv(stored, grid_path, row.names = FALSE)

fine <- seq(.02, 4, length.out = 300)
cells <- outer(fine, fine, function(gC, gH) {
  z <- game(gC, gH, xi_map); records_per_cell(kappa_closed(z$p, z$b, z$dq))
})

marked <- data.frame(label = c("1", "2", "3"), g_C = c(1.2, .5, 2.5), g_H = c(1.2, 1.5, 1))
xi_grid <- exp(seq(log(.03), log(30), length.out = 200))
by_xi <- lapply(seq_len(nrow(marked)), function(i) {
  vapply(xi_grid, function(xi) {
    z <- game(marked$g_C[i], marked$g_H[i], xi); records_per_cell(kappa_closed(z$p, z$b, z$dq))
  }, numeric(1))
})

weak_slope <- vapply(seq_len(nrow(marked)), function(i) {
  y <- vapply(c(1e-4, 2e-4), function(xi) {
    z <- game(marked$g_C[i], marked$g_H[i], xi); records_per_cell(kappa_closed(z$p, z$b, z$dq))
  }, numeric(1))
  log(y[2] / y[1]) / log(2)
}, numeric(1))
stopifnot(all(abs(weak_slope + 4) < .01))
strong_limit <- vapply(seq_len(nrow(marked)), function(i) {
  z <- game(marked$g_C[i], marked$g_H[i], 1e8); records_per_cell(kappa_closed(z$p, z$b, z$dq))
}, numeric(1))

map_grid <- expand.grid(g_C = fine, g_H = fine)
map_grid$records <- as.vector(cells)
map_grid$log_records <- log10(pmin(map_grid$records, 1e7))
map_grid$band <- cut(map_grid$records, c(1, 10^(1:6), Inf),
                     labels = as.character(0:6), right = FALSE)
map_grid$band[is.infinite(map_grid$records)] <- "6"
stopifnot(!anyNA(map_grid$band))
ramp <- c("#edf5fb", "#c8dfef", "#9dc2dd", "#6e9ec4", "#487aa5", "#2e5782", "#193558")
band_labels <- expression(1, 10, 10^2, 10^3, 10^4, 10^5, 10^6 * "+")
map_panel <- ggplot(map_grid, aes(g_C, g_H)) +
  geom_raster(aes(fill = band)) +
  geom_contour(aes(z = log_records), breaks = 1:5, colour = "white", linewidth = .27) +
  annotate("segment", x = 2, y = 0, xend = 4, yend = 2, linetype = "dashed",
           colour = figure_ink, linewidth = .46) +
  geom_point(data = marked, shape = 21, fill = "white", colour = figure_ink,
             stroke = .44, size = 2.15) +
  geom_text(data = marked, aes(label = label), nudge_y = .22, family = figure_font,
            fontface = "bold", size = 2.65) +
  scale_x_continuous(breaks = 0:4, limits = c(0, 4.05), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = 0:4, limits = c(0, 4.05), expand = expansion(mult = 0)) +
  scale_fill_manual(values = ramp, breaks = as.character(0:6), labels = band_labels, drop = FALSE,
                    guide = guide_legend(reverse = TRUE, title.position = "top")) +
  labs(x = expression("C advantage when rare, " * g[C]),
       y = expression("H advantage when rare, " * g[H]), tag = "a", fill = "Records per cell") +
  figure_theme() +
  theme(legend.position = "right", legend.key.width = grid::unit(10, "pt"),
        legend.key.height = grid::unit(11, "pt"))

contrast <- do.call(rbind, lapply(seq_len(nrow(marked)), function(i) {
  data.frame(strength = xi_grid, records = by_xi[[i]], game = factor(i, levels = 1:3))
}))
endpoints <- contrast[contrast$strength == max(xi_grid), ]
contrast_panel <- ggplot(contrast, aes(strength, records, colour = game, linetype = game)) +
  geom_vline(xintercept = xi_map, colour = "#858585", linetype = "dotted", linewidth = .36) +
  annotate("segment", x = .03, xend = .1, y = 2e3, yend = 2e3 * (.1 / .03)^-4,
           colour = "#676767", linewidth = .38) +
  annotate("text", x = .108, y = 2e3 * (.1 / .03)^-4, label = "Slope -4",
           hjust = 0, colour = "#676767", family = figure_font, size = 2.55) +
  geom_line(linewidth = .58) +
  geom_text(data = endpoints, aes(x = 34, label = game), colour = figure_ink,
            family = figure_font, fontface = "bold", size = 2.65, show.legend = FALSE) +
  scale_colour_manual(values = rep(plot_colors, length.out = nrow(marked))) +
  scale_linetype_manual(values = c("solid", "dashed", "dotdash")) +
  scale_x_log10(breaks = c(.03, .1, .3, 1, 3, 10, 30),
                labels = c("0.03", "0.1", "0.3", "1", "3", "10", "30")) +
  scale_y_log10(breaks = 10^(0:6), labels = scales::label_math(10^.x, log10)) +
  labs(x = expression("Selection contrast, " * xi), y = "Records per cell", tag = "b") +
  figure_theme() +
  theme(legend.position = "none")
save_figure(patchwork::wrap_plots(map_panel, contrast_panel, widths = c(1.18, 1)),
            figure_path, 3.05)

checks <- data.frame(
  quantity = c("max_error_slope_and_curvature_formula", "max_relative_error_kappa_closed_form",
               "kappa_fig1_pair", "kappa_S13_game", "records_per_cell_5pct_S13_game",
               paste0("N_one_minus_affinity_S13_N", finite$N),
               paste0("records_per_cell_5pct_game_", marked$label, "_xi_10_9"),
               paste0("weak_selection_log_slope_game_", marked$label),
               paste0("records_per_cell_5pct_game_", marked$label, "_strong_limit"),
               "min_records_per_cell_map_grid"),
  value = c(derivative_error, closed_error, kappa_closed(.5, -1.2, 2, 1, 8), kappa_s13,
            records_per_cell(kappa_s13), finite$N_one_minus_affinity,
            vapply(seq_len(nrow(marked)), function(i) {
              z <- game(marked$g_C[i], marked$g_H[i], xi_map); records_per_cell(kappa_closed(z$p, z$b, z$dq))
            }, numeric(1)),
            weak_slope, strong_limit, min(cells)))

printed <- function(name, reported, digits) {
  value <- checks$value[checks$quantity == name]
  stopifnot(length(value) == 1L, round(value, digits) == reported)
}
printed("kappa_S13_game", 0.0648, 4)
printed("records_per_cell_5pct_S13_game", 20.9, 1)
printed("N_one_minus_affinity_S13_N320", 0.0673, 4)
printed("N_one_minus_affinity_S13_N1280", 0.0654, 4)
printed("N_one_minus_affinity_S13_N5120", 0.0649, 4)
printed("records_per_cell_5pct_game_1_strong_limit", 5.3, 1)
printed("records_per_cell_5pct_game_2_strong_limit", 0.79, 2)
printed("records_per_cell_5pct_game_3_strong_limit", 150, 0)
stopifnot(abs(qnorm(.95) - 1.645) < 5e-4)
return_times <- seq(0, 6, by = .02)
gaps <- mapply(function(gC, gH) {
  z <- game(gC, gH, xi_map)
  path_p <- fraction_return(return_times, z$p + .2, z$eta_P, r)
  path_q <- fraction_return(return_times, z$p + .2, z$eta_Q, r)
  100 * abs(tail(path_p - path_q, 1))
}, marked$g_C, marked$g_H)
stopifnot(round(gaps, 2) == c(.31, .52, .09))
checks <- rbind(checks, data.frame(quantity = paste0("forecast_gap_pp_game_", marked$label),
                                   value = gaps))
write.csv(checks, checks_path, row.names = FALSE)
print(checks, digits = 6, row.names = FALSE)
cat("All values printed in Supplement S1.4 match at their printed precision.\n")
cat("Minimum on the map at g_C =", fine[which(cells == min(cells), arr.ind = TRUE)[1]],
    ", g_H =", fine[which(cells == min(cells), arr.ind = TRUE)[2]], "\n")
