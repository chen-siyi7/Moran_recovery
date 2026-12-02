library(ggplot2)
plot_colors <- c("#F8766D", "#00BFC4")

figure_font <- "Helvetica"
figure_ink <- "#252525"

figure_theme <- function() {
  theme_classic(base_size = 8.5, base_family = figure_font) +
    theme(
      axis.line = element_line(colour = figure_ink, linewidth = .35),
      axis.ticks = element_line(colour = figure_ink, linewidth = .33),
      axis.ticks.length = grid::unit(2.4, "pt"),
      axis.text = element_text(colour = figure_ink, size = 8),
      axis.title = element_text(colour = figure_ink, size = 8.5),
      plot.tag = element_text(face = "bold", colour = figure_ink, size = 11),
      plot.title = element_text(face = "plain", size = 8.5),
      plot.margin = margin(4, 6, 3, 4),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 8.5, colour = figure_ink),
      legend.position = "bottom",
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 8),
      legend.key.width = grid::unit(13, "pt"),
      legend.key.height = grid::unit(10, "pt"),
      legend.margin = margin(),
      legend.box.margin = margin(),
      legend.spacing.x = grid::unit(3, "pt")
    )
}

save_figure <- function(plot, path, height) {
  ggsave(path, plot = plot, width = 7.08, height = height, units = "in",
         device = grDevices::pdf, family = figure_font, useDingbats = FALSE,
         bg = "white")
}

fraction_return <- function(time, start, eta, turnover = 1) {
  drift <- function(fraction) {
    change <- expm1(eta(fraction))
    turnover * fraction * (1 - fraction) * change / (1 + fraction * change)
  }
  fraction <- rep(start, length(time))
  for (i in seq_along(diff(time))) {
    interval <- time[i + 1L] - time[i]
    x <- fraction[i]
    k1 <- drift(x)
    k2 <- drift(x + interval * k1 / 2)
    k3 <- drift(x + interval * k2 / 2)
    k4 <- drift(x + interval * k3)
    fraction[i + 1L] <- x + interval * (k1 + 2 * k2 + 2 * k3 + k4) / 6
  }
  fraction
}
