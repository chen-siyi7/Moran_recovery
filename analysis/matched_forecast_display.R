args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args)>=1L) args[1L] else "tpb_revision/results"
manuscript_dir <- if (length(args)>=2L) args[2L] else "tpb_revision/manuscript"
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(file.path(results_dir,"matched_forecast.csv"))
stopifnot(all(c("complete","noisy_visits","exact_visits") %in% unique(d$scheme)))

complete <- subset(d,scheme=="complete")
noisy <- subset(d,scheme=="noisy_visits")
stopifnot(identical(complete$N,noisy$N), identical(complete$cultures,noisy$cultures))
numbers <- format(complete$N,big.mark=",",trim=TRUE)
cultures <- format(complete$cultures,big.mark=",",trim=TRUE)
data_rows <- sprintf("%s & %s & %.1f & %.1f & %.2f & %.2f \\\\",
                     numbers,cultures,100*complete$test_error,100*noisy$test_error,
                     complete$rmse_pp,noisy$rmse_pp)
table <- c("\\setlength{\\tabcolsep}{5pt}",
           "\\begin{tabular}{@{}rrrrrr@{}}\\toprule",
           "& & \\multicolumn{2}{c}{Testing error (\\%)} & \\multicolumn{2}{c}{Forecast RMSE (pp)}\\\\",
           "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
           "Cells & Cultures & Complete & Noisy visits & Complete & Noisy visits\\\\\\midrule",
           data_rows,"\\bottomrule","\\end{tabular}")
writeLines(table,file.path(manuscript_dir,"matched_forecast_table.tex"))

source("tpb_revision/analysis/figure_style.R")
selected <- subset(d,scheme!="exact_visits")
metrics <- c("Testing error (%)","Forecast RMSE\n(% of midpoint)")
plot_data <- rbind(transform(selected,measure=metrics[1L], value=100*test_error),
                   transform(selected,measure=metrics[2L], value=100*rmse_pp/midpoint_pp))
plot_data$measure <- factor(plot_data$measure,levels=metrics)
plot_data$cells <- factor(paste(format(plot_data$N,big.mark=",",trim=TRUE),"cells"),
                          levels=c("160 cells","640 cells","1,280 cells"))
scheme_labels <- c("Complete records","Noisy count visits","Complete-record limit")
plot_data$scheme <- factor(plot_data$scheme,levels=c("complete","noisy_visits"),
                           labels=scheme_labels[1:2])
plot_data$scheme <- factor(as.character(plot_data$scheme),levels=scheme_labels)
baselines <- data.frame(measure=factor(metrics,levels=metrics), baseline=c(50,100))
constants <- read.csv(file.path(results_dir, "forecast_limit_constants.csv"))
kappa <- constants$value[constants$quantity == "kappa"]
stopifnot(length(kappa) == 1L, kappa > 0)
ratios <- exp(seq(log(min(plot_data$ratio)), log(max(plot_data$ratio)), length.out = 100))
limit_rmse <- function(ratio) {
  mean <- -4 * ratio * kappa
  sd <- sqrt(8 * ratio * kappa)
  100 * sqrt(2 * integrate(function(u) plogis(u) * dnorm(u, mean, sd), -Inf, Inf)$value)
}
limits <- rbind(data.frame(ratio = ratios, measure = metrics[1L],
                           value = 100 * pnorm(-sqrt(2 * ratios * kappa))),
                data.frame(ratio = ratios, measure = metrics[2L],
                           value = vapply(ratios, limit_rmse, numeric(1))))
limits$measure <- factor(limits$measure, levels = metrics)
limits$scheme <- factor(scheme_labels[3L], levels = scheme_labels)
forecast_row <- function(metric, tag, y_breaks) {
  plotted <- plot_data[plot_data$measure == metric, ]
  guide_line <- limits[limits$measure == metric, ]
  baseline <- baselines$baseline[baselines$measure == metric]
  ggplot(plotted, aes(ratio, value, colour = scheme, shape = scheme, linetype = scheme)) +
    geom_hline(yintercept = baseline, linetype = "dotted", colour = "#737373", linewidth = .4) +
    geom_line(linewidth = .55) +
    geom_point(size = 1.85) +

    geom_line(data = guide_line, aes(ratio, value, colour = scheme, linetype = scheme),
              inherit.aes = FALSE, linewidth = .45) +
    facet_grid(~ cells) +
    scale_colour_manual(values = c(plot_colors, figure_ink), drop = FALSE) +
    scale_shape_manual(values = c(16, 17, NA), drop = FALSE) +
    scale_linetype_manual(values = c("solid", "dashed", "longdash"), drop = FALSE) +
    scale_x_continuous(transform = "log2", breaks = c(.25, .5, 1, 2, 4),
                       labels = c("0.25", "0.5", "1", "2", "4")) +
    scale_y_continuous(limits = c(0, NA), breaks = y_breaks, expand = expansion(mult = c(0, .08))) +
    labs(x = "Independent cultures / cells per culture", y = metric, tag = tag,
         colour = NULL, shape = NULL, linetype = NULL) +
    figure_theme() +
    theme(panel.spacing.x = grid::unit(10, "pt"))
}
testing <- forecast_row(metrics[1L], "a", seq(0, 50, 10)) +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank())
forecast <- forecast_row(metrics[2L], "b", seq(0, 100, 25)) +
  theme(strip.text.x = element_blank())
figure <- patchwork::wrap_plots(testing, forecast, ncol = 1, heights = c(1, 1.12),
                                guides = "collect") &
  theme(legend.position = "bottom", legend.key.width = grid::unit(26, "pt"))
save_figure(figure, file.path(manuscript_dir, "fig_matched_forecast.pdf"), 3.63)
