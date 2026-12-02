source("R/moran_recovery_functions.R")
data <- read.csv("tpb_revision/data/frenkel_2015/figure1A_trajectories.csv")
stored <- read.csv("tpb_revision/results/frenkel_recovery_scores.csv")
output_path <- "tpb_revision/results/frenkel_plateau_check.csv"

followup <- c(10, 20, 30)
late_visits <- c(130, 160)
required <- c(0, followup, late_visits)
stopifnot(nrow(data) == 534L, length(unique(data$culture)) == 68L,
          !anyDuplicated(data[c("culture", "generation")]))
starts <- subset(data, generation == 0 & fraction >= .01 & fraction <= .99)
eligible <- vapply(starts$culture, function(culture) {
  all(required %in% data$generation[data$culture == culture])
}, logical(1))
starts <- starts[eligible, c("population", "culture", "fraction")]
names(starts)[3] <- "anchor"
stopifnot(nrow(starts) == 56L)
data <- merge(subset(data, culture %in% starts$culture), starts, by = c("population", "culture"))
early <- subset(data, generation %in% followup)

predict_fitted_shape <- function(anchor, generation, center, rho, shape) {
  if (rho == 1) return(anchor)
  log_odds <- qlogis(center)
  change <- qlogis(anchor) - log_odds
  retention <- rho^(generation/10)
  displacement <- if (abs(shape) < 1e-8) {
    retention * change
  } else {
    log1p(retention * expm1(shape * change)) / shape
  }
  plogis(log_odds + displacement)
}

fit_curve_shape <- function(training, center, rho, bound) {
  loss <- function(retention, shape) {
    prediction <- predict_fitted_shape(training$anchor, training$generation, center,
                                       retention, shape)
    mean((training$fraction - prediction)^2)
  }
  refine <- function(objective, grid) {
    score <- vapply(grid, objective, numeric(1))
    ends <- c(1L, length(grid))
    interior <- seq.int(2L, length(grid)-1L)
    local <- interior[score[interior] <= score[interior-1L] &
                      score[interior] <= score[interior+1L]]
    fits <- lapply(local, function(i) optimize(objective, grid[c(i-1L, i+1L)], tol = 1e-8))
    candidates <- c(grid[ends], vapply(fits, function(fit) fit$minimum, numeric(1)))
    values <- c(score[ends], vapply(fits, function(fit) fit$objective, numeric(1)))
    i <- which.min(values)
    list(parameter = candidates[i], value = values[i])
  }
  profile <- function(shape) refine(function(retention) loss(retention, shape), seq(0, 1, by = .05))
  shape <- refine(function(shape) profile(shape)$value, seq(-bound, bound, length.out = 25L))$parameter
  fit <- profile(shape)
  stopifnot(fit$value <= loss(rho, 0) + 1e-9)
  c(fit$parameter, shape)
}

late_mean <- function(cultures) {
  aggregate(fraction ~ culture, subset(data, culture %in% cultures & generation %in% late_visits), mean)
}

run_forecasts <- function(plateau = c("all", "six_nearest"), fit_size = 6, excluded_distance = .025,
                          shape_bound = NULL) {
  plateau <- match.arg(plateau)
  outcomes <- lapply(seq_len(nrow(starts)), function(i) {
    target <- starts[i, ]
    training <- subset(starts, population == target$population &
                               abs(anchor - target$anchor) > excluded_distance)
    center <- median(late_mean(training$culture)$fraction)
    training <- training[order(abs(training$anchor - center), training$culture), ]
    central <- head(training$culture, fit_size)
    shared <- head(central, fit_size - 2L)
    candidates <- subset(training, !culture %in% shared)
    extremes <- candidates$culture[c(which.min(candidates$anchor), which.max(candidates$anchor))]
    wider <- c(shared, extremes)
    if (plateau == "six_nearest") center <- median(late_mean(central)$fraction)

    fit_data <- function(cultures) {
      fit <- subset(early, culture %in% cultures)
      fit$elapsed <- fit$generation
      stopifnot(nrow(fit) == length(cultures) * length(followup))
      fit
    }
    near_data <- fit_data(central)
    wide_data <- fit_data(wider)
    near_rho <- fit_retention(near_data, center, period = 10, shape = "logit")
    wide_rho <- fit_retention(wide_data, center, period = 10, shape = "logit")
    test <- subset(early, culture == target$culture)
    distance <- abs(target$anchor - median(late_mean(training$culture)$fraction))
    narrow_range <- range(training$anchor[match(central, training$culture)])
    wider_range <- range(training$anchor[match(wider, training$culture)])
    outside <- function(limits) target$anchor < limits[1] || target$anchor > limits[2]
    forecasts <- data.frame(
      test[c("population", "culture", "generation", "anchor", "fraction")],
      band = if (distance >= .2) "far" else if (distance <= .12) "near" else "intermediate",
      plateau = center,
      outside_both = outside(narrow_range) && outside(wider_range),
      near_forecast = predict_fraction(test$anchor, test$generation, near_rho, "logit", center, period = 10),
      wider_forecast = predict_fraction(test$anchor, test$generation, wide_rho, "logit", center, period = 10)
    )
    if (!is.null(shape_bound)) {
      near <- fit_curve_shape(near_data, center, near_rho, shape_bound)
      wide <- fit_curve_shape(wide_data, center, wide_rho, shape_bound)
      forecasts$near_flex <- predict_fitted_shape(test$anchor, test$generation, center, near[1L], near[2L])
      forecasts$wider_flex <- predict_fitted_shape(test$anchor, test$generation, center, wide[1L], wide[2L])
      forecasts$near_shape <- near[2L]
      forecasts$wider_shape <- wide[2L]
    }
    forecasts
  })
  do.call(rbind, outcomes)
}

summarize <- function(z, label) {
  far <- subset(z, band == "far")
  per_culture <- aggregate(cbind(near = (near_forecast - fraction)^2,
                                 wider = (wider_forecast - fraction)^2) ~ culture, far, mean)
  data.frame(plateau = label, far_cultures = length(unique(far$culture)),
             narrow_rmse_pp = 100 * sqrt(mean((far$fraction - far$near_forecast)^2)),
             wider_rmse_pp = 100 * sqrt(mean((far$fraction - far$wider_forecast)^2)),
             cultures_improved = sum(per_culture$wider < per_culture$near))
}

primary_forecasts <- run_forecasts("all", shape_bound = 2)
primary <- summarize(primary_forecasts, "all retained cultures (primary)")
ref <- subset(stored, analysis == "primary" & population == "all" & starts == "far")
stopifnot(abs(primary$narrow_rmse_pp - ref$near_rmse_pp) < 1e-9,
          abs(primary$wider_rmse_pp - ref$wider_rmse_pp) < 1e-9)
cat("Primary analysis matches tpb_revision/results/frenkel_recovery_scores.csv.\n")

outside_both <- summarize(subset(primary_forecasts, outside_both), "starts outside both training ranges")
stopifnot(outside_both$far_cultures == 10L,
          round(outside_both$narrow_rmse_pp, 2) == 6.42,
          round(outside_both$wider_rmse_pp, 2) == 2.57)
result <- rbind(primary, summarize(run_forecasts("six_nearest"), "six nearest retained cultures"), outside_both)
write.csv(result, output_path, row.names = FALSE)
print(result, digits = 4, row.names = FALSE)

shape_scores <- function(forecasts, bound) {
  far <- subset(forecasts, band == "far")
  stopifnot(length(unique(far$culture)) == 36L)
  summaries <- lapply(c("near", "wider"), function(design) {
    prefix <- paste0(design, "_")
    fixed <- far[[paste0(prefix, "forecast")]]
    fitted <- far[[paste0(prefix, "flex")]]
    shape <- far[[paste0(prefix, "shape")]]
    score <- function(predictions) 100 * sqrt(mean((far$fraction - predictions)^2))
    data.frame(bound = bound, training = design, cultures = length(unique(far$culture)),
               fixed_rmse_pp = score(fixed), fitted_rmse_pp = score(fitted),
               shape_at_bound = length(unique(far$culture[abs(shape) > bound - 1e-6])))
  })
  do.call(rbind, summaries)
}
shape_results <- rbind(shape_scores(primary_forecasts, 2),
                       shape_scores(run_forecasts("all", shape_bound = 4), 4))
write.csv(shape_results, "tpb_revision/results/frenkel_fitted_shape.csv", row.names = FALSE)
print(shape_results, digits = 5, row.names = FALSE)
