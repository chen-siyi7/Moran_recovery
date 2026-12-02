source("tpb_revision/analysis/figure_style.R")
source("R/moran_recovery_functions.R")

args <- commandArgs(trailingOnly = TRUE)
figure_dir <- if (length(args)) args[1L] else "tpb_revision/manuscript"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
results_dir <- "tpb_revision/results"

size <- read.csv(file.path(results_dir, "curvature_crossover.csv"))
curvature <- rbind(
  data.frame(N = size$N, information = size$equilibrium, start = .5),
  data.frame(N = size$N, information = size$displaced, start = .7)
)
divergence <- read.csv(file.path(results_dir, "curvature_kl.csv"))
start_labels <- c("Equilibrium start (0.5)", "Displaced start (0.7)")

size_panel <- function(data, metric, axis_title, tag, x_breaks, y_breaks, y_labels) {
  data$start <- factor(data$start, levels = c(.5, .7), labels = start_labels)
  data$value <- data[[metric]]
  ggplot(data, aes(N, value, colour = start, shape = start, linetype = start)) +
    geom_line(linewidth = .53) +
    geom_point(size = 1.6) +
    scale_colour_manual(values = plot_colors) +
    scale_shape_manual(values = c(16, 17)) +
    scale_linetype_manual(values = c("solid", "dashed")) +
    scale_x_log10(breaks = x_breaks, labels = scales::label_comma()) +
    scale_y_log10(breaks = y_breaks, labels = y_labels) +
    labs(x = "Cells per culture", y = axis_title, tag = tag,
         colour = NULL, shape = NULL, linetype = NULL) +
    figure_theme()
}

information_panel <- size_panel(curvature, "information", "Curvature information per culture",
                                "a", c(20, 160, 1280, 10240, 40960), 10^(-4:-1),
                                scales::label_math(10^.x, log10))
divergence_panel <- size_panel(divergence, "KL", "KL divergence per culture",
                               "b", c(20, 80, 320, 1280), c(.003, .01, .03, .1, .3),
                               function(x) format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE))
upper <- patchwork::wrap_plots(information_panel, divergence_panel, guides = "collect") &
  theme(legend.position = "bottom")

time <- seq(0, 8, by = .05)
laws <- c("Affine log fitness", "Quadratic log fitness")
starts <- c(.7, .9)
return_data <- do.call(rbind, lapply(starts, function(start) {
  do.call(rbind, lapply(seq_along(laws), function(i) {
    q <- c(0, 2)[i]
    eta <- function(f) -1.2 * (f - .5) + q * (f - .5)^2
    data.frame(time = time, start = start, law = factor(laws[i], levels = laws),
               fraction = fraction_return(time, start, eta))
  }))
}))
return_data$path <- interaction(return_data$law, return_data$start)
forecast_points <- subset(return_data, time == 6)
reference <- read.csv(file.path(results_dir, "recovery_gap_grid.csv"))
for (start in starts) for (i in seq_along(laws)) {
  recorded <- reference[reference$start == start, ]
  plotted <- return_data[return_data$law == laws[i] & return_data$start == start, ]
  stopifnot(nrow(recorded) > 0L,
            max(abs(plotted$fraction[match(recorded$time, time)] -
                    recorded[[c("affine", "quadratic")[i]]])) < 1e-9)
}
stopifnot(nrow(forecast_points) == 4L)
gaps <- do.call(rbind, lapply(starts, function(start) {
  at <- forecast_points[forecast_points$start == start, ]
  data.frame(start = start, low = min(at$fraction), high = max(at$fraction))
}))
gaps$label <- sprintf("%.1f pp", 100 * (gaps$high - gaps$low))

gaps$x <- ifelse(gaps$start == .7, 6, 6.15)
gaps$y <- ifelse(gaps$start == .7, gaps$low - .016, (gaps$low + gaps$high) / 2)
gaps$hjust <- ifelse(gaps$start == .7, .5, 0)
gaps$vjust <- ifelse(gaps$start == .7, 1, .5)
start_labels <- data.frame(time = .25, fraction = starts + .008,
                           label = sprintf("From %.1f", starts))
recovery_panel <- ggplot(return_data, aes(time, fraction, colour = law, linetype = law)) +
  geom_segment(data = gaps, aes(x = 6, xend = 6, y = low, yend = high), inherit.aes = FALSE,
               colour = "#6f6f6f", linewidth = .5) +
  geom_line(aes(group = path), linewidth = .58) +
  geom_point(data = forecast_points, aes(shape = law), size = 1.7, show.legend = FALSE) +
  geom_text(data = start_labels, aes(time, fraction, label = label), inherit.aes = FALSE,
            hjust = 0, vjust = 0, size = 2.5, colour = figure_ink) +
  geom_text(data = gaps, aes(x, y, label = label, hjust = hjust, vjust = vjust),
            inherit.aes = FALSE, size = 2.5, colour = "#525252") +
  scale_colour_manual(values = plot_colors) +
  scale_linetype_manual(values = c("solid", "dashed")) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = seq(0, 8, by = 2)) +
  scale_y_continuous(breaks = seq(.5, .9, by = .1), labels = scales::label_number(accuracy = .1),
                     expand = expansion(mult = c(.1, .08))) +
  labs(x = "Time after the shift (turnover units)", y = "Focal-cell fraction", tag = "c",
       colour = NULL, linetype = NULL) +
  figure_theme() +
  theme(legend.position = "inside", legend.position.inside = c(.99, .97),
        legend.justification = c(1, 1))
save_figure(patchwork::wrap_plots(upper, recovery_panel, ncol = 1, heights = c(1.07, 1)),
            file.path(figure_dir, "fig1_information.pdf"), 4.45)

yeast <- read.csv(file.path(results_dir, "frenkel_recovery_forecasts.csv"))
yeast$squared_gap <- (yeast$curve1 - yeast$curve2)^2
gap <- aggregate(squared_gap ~ culture + band + distance,
                 subset(yeast, band != "intermediate"), mean)
gap$difference <- 100 * sqrt(gap$squared_gap)
gap$distance <- 100 * gap$distance
gap$band <- factor(gap$band, levels = c("near", "far"),
                   labels = c("Near starts", "Displaced starts"))
stopifnot(identical(as.integer(table(gap$band)), c(17L, 36L)))
yeast_gap <- ggplot(gap, aes(distance, difference, colour = band, shape = band)) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = plot_colors) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = seq(0, 80, 20)) +
  scale_y_continuous(breaks = seq(0, 20, 5)) +
  labs(x = "Distance from plateau (percentage points)", y = "Forecast gap (percentage points)",
       tag = "a", colour = NULL, shape = NULL) +
  figure_theme()

scores <- subset(read.csv(file.path(results_dir, "frenkel_recovery_scores.csv")),
                 analysis == "primary" & starts == "far")
populations <- c("all", "black", "gold", "green")
scores <- scores[match(populations, scores$population), ]
scores$group <- factor(scores$population, levels = rev(populations),
                       labels = c("Population 3", "Population 2", "Population 1", "Pooled"))
designs <- c("Closest training starts", "Wider training starts")
yeast_errors <- rbind(
  data.frame(group = scores$group, rmse = scores$near_rmse_pp, design = designs[1L]),
  data.frame(group = scores$group, rmse = scores$wider_rmse_pp, design = designs[2L])
)
yeast_errors$design <- factor(yeast_errors$design, levels = designs)
yeast_accuracy <- ggplot(yeast_errors, aes(rmse, group, colour = design, shape = design)) +
  geom_segment(data = scores, aes(x = near_rmse_pp, xend = wider_rmse_pp, y = group, yend = group),
               inherit.aes = FALSE, colour = "#aaaaaa", linewidth = .48) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = plot_colors) +
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(breaks = seq(0, 10, 2), limits = c(0, 10)) +
  labs(x = "Held-out RMSE (percentage points)", y = NULL, tag = "b",
       colour = NULL, shape = NULL) +
  figure_theme() +
  theme(axis.ticks.y = element_blank())
save_figure(patchwork::wrap_plots(yeast_gap, yeast_accuracy),
            file.path(figure_dir, "fig_yeast_recovery.pdf"), 2.68)

bacteria <- subset(read.csv(file.path(results_dir, "bacterial_paired_forecasts.csv")), fit == "all")
stopifnot(nrow(bacteria) == 36L, length(unique(bacteria$center)) == 1L,
          length(unique(bacteria$rho)) == 1L)
inocula <- c("Low inoculum", "High inoculum")
windows <- c("late", "early")
anchors <- bacteria[!duplicated(bacteria[c("window", "test")]), ]
stopifnot(nrow(anchors) == 12L)
observations <- rbind(
  bacteria[c("window", "start", "elapsed", "observed")],
  transform(anchors, elapsed = 0, observed = anchor)[c("window", "start", "elapsed", "observed")]
)
curves <- do.call(rbind, lapply(windows, function(window) {
  z <- bacteria[bacteria$window == window, ]
  time <- seq(0, max(z$elapsed), length.out = 120)
  do.call(rbind, lapply(c("low", "high"), function(start) {
    f0 <- anchors$anchor[anchors$start == start & anchors$window == window]
    do.call(rbind, lapply(c("cloglog", "reflected"), function(curve) {
      value <- vapply(time, function(elapsed) {
        mean(predict_fraction(f0, elapsed, z$rho[1L], curve, z$center[1L]))
      }, numeric(1))
      data.frame(window = window, start = start, elapsed = time, prediction = 100 * value,
                 curve = curve)
    }))
  }))
}))
observations$observed <- 100 * observations$observed
observations$start <- factor(observations$start, levels = c("low", "high"), labels = inocula)
curves$start <- factor(curves$start, levels = c("low", "high"), labels = inocula)
curves$curve <- factor(curves$curve, levels = c("cloglog", "reflected"), labels = c("Curve 1", "Curve 2"))

bacteria_panel <- function(panel, title, tag) {
  ggplot() +
    geom_hline(yintercept = 100 * bacteria$center[1L], colour = "#737373",
               linetype = "dotted", linewidth = .42) +
    geom_line(data = curves[curves$window == panel, ],
              aes(elapsed, prediction, colour = start, linetype = curve), linewidth = .53,
              show.legend = c(colour = FALSE, linetype = TRUE)) +
    geom_point(data = observations[observations$window == panel, ],
               aes(elapsed, observed, colour = start, shape = start), size = 1.7, alpha = .85) +
    scale_colour_manual(values = plot_colors) +
    scale_shape_manual(values = c(16, 17)) +
    scale_linetype_manual(values = c("solid", "dashed")) +
    scale_x_continuous(breaks = c(0, 6, 12, 18), limits = c(0, max(curves$elapsed))) +
    scale_y_continuous(breaks = seq(0, 100, 25), limits = c(0, 100)) +
    labs(x = "Hours from forecast start", y = "Methionine auxotroph (%)", title = title,
         tag = tag, colour = NULL, shape = NULL, linetype = NULL) +
    figure_theme() +
    guides(colour = guide_legend(order = 1, override.aes = list(alpha = 1)),
           shape = guide_legend(order = 1), linetype = guide_legend(order = 2))
}
bacteria_plot <- patchwork::wrap_plots(bacteria_panel("late", "Start at 24 h", "a"),
                                      bacteria_panel("early", "Start at inoculation", "b"),
                                      guides = "collect") &
  theme(legend.position = "bottom")
save_figure(bacteria_plot, file.path(figure_dir, "fig7_turbidostat.pdf"), 2.65)

rscript <- file.path(R.home("bin"), "Rscript")
if (system2(rscript, c("--vanilla", "tpb_revision/analysis/matched_forecast_display.R",
                     "tpb_revision/results", shQuote(figure_dir))) != 0L) {
  stop("Could not render the matched forecast figure.")
}
if (system2(rscript, c("--vanilla", "tpb_revision/analysis/game_plane_curvature.R",
                     shQuote(tempdir()), shQuote(figure_dir))) != 0L) {
  stop("Could not render the payoff figure.")
}
