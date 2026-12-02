options(digits = 15)
output_path <- "tpb_revision/results/density_volume_checks.csv"

pairs <- read.csv("tpb_revision/results/stromal_size_matches.csv")
area_ratio <- 30
fraction_gap <- abs(pairs$macrophage_fraction_day3_large - pairs$macrophage_fraction_day3_small)
day3_ratio <- pairs$total_day3_large / (area_ratio * pairs$total_day3_small)
day7_ratio <- pairs$total_day7_large / (area_ratio * pairs$total_day7_small)
stopifnot(nrow(pairs) == 9L, all(fraction_gap <= .05), all(day3_ratio >= 1 / 1.2 & day3_ratio <= 1.2),
          all(is.finite(day7_ratio)))
day7_factor <- pmax(day7_ratio, 1 / day7_ratio)
closest_day7 <- min(day7_factor)
stopifnot(closest_day7 > 1.2, round(closest_day7, 2) == 1.41)

variances <- read.csv("tpb_revision/data/ascensao_2025/endpoint_variances.csv")
stopifnot(identical(variances$volume_ml, c(.1, 1, 10)))
slope <- unname(coef(lm(log(fraction_variance) ~ log(volume_ml), variances))[2])
fold_drop <- variances$fraction_variance[1] / variances$fraction_variance[3]
stopifnot(round(slope, 2) == -0.50,
          fold_drop > 8, fold_drop < 12)

result <- data.frame(
  quantity = c("stromal_day3_pairs", "stromal_day7_pairs_within_factor_1.2",
               "stromal_closest_day7_density_factor", "volume_log_variance_slope",
               "volume_variance_fold_drop_0.1_to_10_ml"),
  value = c(nrow(pairs), sum(day7_factor <= 1.2), closest_day7, slope, fold_drop),
  reported = c("nine pairs", "none (diverged by day 7)", "1.41", "about -0.50", "about tenfold"))
write.csv(result, output_path, row.names = FALSE)
print(result, digits = 6, row.names = FALSE)
cat("All values match Supplement S6.4 and S6.5.\n")
