args <- commandArgs(trailingOnly = TRUE)
with_partner <- length(args) == 3L && args[3L] == "partner"
if (length(args) != 2L && !with_partner) {
  stop("Run from the workspace root with the published workbook, output directory and optional 'partner' argument.")
}
source("R/moran_recovery_functions.R")
if (with_partner) {
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  source(file.path(dirname(script), "grandel_partner_model.R"))
}
dir.create(args[2L], showWarnings = FALSE, recursive = TRUE)

d <- subset(read.csv("tpb_revision/data/grandel_2025/plate_counts.csv"),
            medium == "unsupplemented" & setpoint == 0.2)
d$vessel <- paste(d$start, d$replicate, sep = "_")
d$actual_h <- d$recorded_s / 3600
total_columns <- paste0("total", 1:3)
focal_columns <- paste0("focal", 1:3)
d$total <- rowMeans(d[total_columns])
d$focal <- rowMeans(d[focal_columns])
d$fraction <- d$focal / d$total
stopifnot(length(unique(d$vessel)) == 9L, all(d$fraction > 0 & d$fraction < 1))

logs <- list()
for (j in 1:3) {
  start <- c("middle", "high", "low")[j]
  sheet <- readxl::read_excel(args[1L], sheet = paste("Supplementary Figure 1", LETTERS[j]),
                             col_names = FALSE, col_types = "numeric", skip = 1,
                             .name_repair = "minimal")
  for (rep in 1:3) {
    vessel <- paste(start, rep, sep = "_")
    columns <- (rep - 1L) * 7L + c(1L, 4L)
    pulses <- setNames(as.data.frame(sheet[columns]), c("seconds", "volume"))
    pulses <- subset(pulses, is.finite(seconds) & is.finite(volume))
    visits <- d$recorded_s[d$vessel == vessel & d$visit_h <= 42]
    stopifnot(all(visits %in% pulses$seconds), all(diff(pulses$seconds) > 0),
              all(pulses$volume > 0 & pulses$volume < 15000))
    origin <- d$recorded_s[d$vessel == vessel & d$visit_h == 0]
    pulses <- subset(pulses, seconds > origin)
    logs[[vessel]] <- data.frame(elapsed = (pulses$seconds - origin) / 3600,
                                  loss = cumsum(log1p(pulses$volume / 15000)),
                                  flow_loss = cumsum(pulses$volume / 15000))
  }
}

dilution_loss <- function(vessel, elapsed, flow = FALSE) {
  log <- logs[[vessel]]
  cumulative <- if (flow) log$flow_loss else log$loss
  c(0, cumulative)[findInterval(elapsed, log$elapsed) + 1L]
}

window <- function(vessels) {
  visits <- subset(d, vessel %in% vessels & visit_h %in% c(0, 6, 12, 18))
  anchors <- subset(visits, visit_h == 0)
  followups <- subset(visits, visit_h > 0)
  anchor_row <- match(followups$vessel, anchors$vessel)
  followups$anchor <- anchors$fraction[anchor_row]
  followups$anchor_total <- anchors$total[anchor_row]
  followups$elapsed <- followups$actual_h - anchors$actual_h[anchor_row]
  stopifnot(!anyNA(anchor_row), all(followups$elapsed > 0),
            all(table(followups$vessel) == 3))
  followups
}

growth_durations <- function(t) {
  cbind(pmin(t, 6), pmin(pmax(t - 6, 0), 6), pmax(t - 12, 0))
}

relative_durations <- function(t, two_rates) {
  if (two_rates) cbind(pmin(t, 6), pmax(t - 6, 0)) else matrix(t, ncol = 1L)
}

forecast_fraction <- function(data, center, rates, two_rates) {
  duration <- relative_durations(data$elapsed, two_rates)
  plogis(qlogis(center) + exp(-drop(duration %*% rates)) * (qlogis(data$anchor) - qlogis(center)))
}

fit_joint <- function(data, center, rho, two_rates = FALSE, overdispersion = FALSE, flow = FALSE) {
  durations <- growth_durations(data$elapsed)
  removal <- mapply(dilution_loss, data$vessel, data$elapsed, MoreArgs = list(flow = flow))
  total_plates <- as.matrix(data[total_columns])
  focal_plates <- as.matrix(data[focal_columns])
  cohorts <- rbind(total_plates, focal_plates)
  plate_means <- rowMeans(cohorts)
  overdisp <- sum(apply(cohorts, 1L, var) - plate_means) / sum(plate_means^2)
  relative <- relative_durations(data$elapsed, two_rates)
  offset <- qlogis(data$anchor) - qlogis(center)
  mean_counts <- function(par) {
    total <- data$anchor_total * exp(drop(durations %*% par[1:3]) - removal)
    shift <- exp(-drop(relative %*% par[-(1:3)])) * offset
    fraction <- plogis(qlogis(center) + shift)
    list(counts = c(total, total * fraction), shift = shift, fraction = fraction)
  }
  use_nb <- overdispersion && overdisp > 0
  loss <- function(par) {
    means <- mean_counts(par)$counts
    if (use_nb) return(-sum(dnbinom(cohorts, mu = means, size = 1 / overdisp, log = TRUE)))
    -sum(dpois(cohorts, lambda = means, log = TRUE))
  }
  gradient <- function(par) {
    expected <- mean_counts(par)
    residual <- 3 * expected$counts - rowSums(cohorts)
    if (use_nb) residual <- residual / (1 + expected$counts * overdisp)
    n <- nrow(data)
    total_resid <- residual[seq_len(n)]
    focal_resid <- residual[n + seq_len(n)]
    c(crossprod(durations, total_resid + focal_resid),
      crossprod(relative, -focal_resid * (1 - expected$fraction) * expected$shift))
  }
  initial_growth <- qr.solve(durations, log(data$total / data$anchor_total) + removal)
  initial_rate <- -log(pmax(rho, exp(-12))) / 6
  starts <- if (two_rates) {
    rbind(c(initial_rate, initial_rate), as.matrix(expand.grid(c(0, 0.1, 0.6), c(0, 0.1, 0.6))))
  } else {
    matrix(c(initial_rate, 0, 0.1, 0.6), ncol = 1L)
  }
  fits <- lapply(seq_len(nrow(starts)), function(i) {
    optim(c(initial_growth, starts[i, ]), loss, gradient, method = "L-BFGS-B",
          lower = c(rep(-3, 3), rep(0, ncol(starts))), upper = c(rep(3, 3), rep(8, ncol(starts))),
          control = list(factr = 1e3, maxit = 500))
  })
  fits <- Filter(function(fit) fit$convergence == 0L && is.finite(fit$value), fits)
  stopifnot(length(fits) > 0L)
  fit <- fits[[which.min(vapply(fits, function(fit) fit$value, numeric(1)))]]
  stopifnot(all(abs(fit$par[1:3]) < 3))
  fit$par
}

fit_fraction_two_rates <- function(data, center, rho) {
  loss <- function(rates) mean((data$fraction - forecast_fraction(data, center, rates, TRUE))^2)
  durations <- relative_durations(data$elapsed, TRUE)
  gradient <- function(rates) {
    shift <- exp(-drop(durations %*% rates)) * (qlogis(data$anchor) - qlogis(center))
    fitted <- plogis(qlogis(center) + shift)
    drop(crossprod(durations, -2 * (fitted - data$fraction) * fitted * (1 - fitted) * shift)) / nrow(data)
  }
  initial_rate <- -log(pmax(rho, exp(-12))) / 6
  starts <- rbind(c(initial_rate, initial_rate), as.matrix(expand.grid(c(0, 0.1, 0.6), c(0, 0.1, 0.6))))
  fits <- lapply(seq_len(nrow(starts)), function(i) {
    optim(starts[i, ], loss, gradient, method = "L-BFGS-B", lower = c(0, 0), upper = c(8, 8),
          control = list(factr = 1e3, maxit = 500))
  })
  fits <- Filter(function(fit) fit$convergence == 0L, fits)
  stopifnot(length(fits) > 0L)
  fit <- fits[[which.min(vapply(fits, function(fit) fit$value, numeric(1)))]]
  fit$par
}

evaluate <- function(training, test, calibrator, design) {
  stopifnot(!any(c(training, calibrator) %in% test$vessel), !calibrator %in% training)
  train <- window(training)
  late <- subset(d, vessel == calibrator & visit_h %in% seq(24, 42, 6))
  center <- mean(late$fraction)
  rho <- fit_retention(train, center)
  removal_forecast <- function(flow = FALSE) {
    rowMeans(vapply(training, dilution_loss, numeric(nrow(test)), elapsed = test$elapsed,
                    flow = flow))
  }
  predicted_loss <- removal_forecast()
  training_loss <- mapply(dilution_loss, train$vessel, train$elapsed)
  separate_growth <- glm.fit(growth_durations(train$elapsed), rowSums(train[total_columns]),
                             offset = log(3 * train$anchor_total) - training_loss,
                             family = poisson())
  stopifnot(separate_growth$converged, all(is.finite(separate_growth$coefficients)))
  separate_total <- test$anchor_total *
    exp(drop(growth_durations(test$elapsed) %*% separate_growth$coefficients) - predicted_loss)
  main_fit <- fit_joint(train, center, rho)
  phase_fit <- fit_joint(train, center, rho, two_rates = TRUE)
  nb_fit <- fit_joint(train, center, rho, overdispersion = TRUE)
  flow_fit <- fit_joint(train, center, rho, flow = TRUE)
  joint_forecast <- function(model, fit, removal, two_rates = FALSE) {
    fraction <- forecast_fraction(test, center, fit[-(1:3)], two_rates)
    total <- test$anchor_total * exp(drop(growth_durations(test$elapsed) %*% fit[1:3]) - removal)
    scores(model, fraction, total)
  }
  scores <- function(model, fraction, total = NA_real_) {
    data.frame(vessel = test$vessel, start = test$start, visit_h = test$visit_h,
               calibrator = calibrator, training = paste(training, collapse = "+"),
               design = design, model = model, observed_fraction = test$fraction,
               forecast_fraction = fraction, observed_metA = test$focal, forecast_metA = total * fraction,
               observed_argC = test$total - test$focal, forecast_argC = total * (1 - fraction))
  }
  previous <- rbind(scores("fraction", predict_fraction(test$anchor, test$elapsed, rho, "logit", center), separate_total),
        scores("fraction_two_rates", forecast_fraction(test, center, fit_fraction_two_rates(train, center, rho), TRUE),
               separate_total),
        joint_forecast("joint", main_fit, predicted_loss),
        joint_forecast("joint_recorded_dilution", main_fit, mapply(dilution_loss, test$vessel, test$elapsed)),
        joint_forecast("joint_two_rates", phase_fit, predicted_loss, TRUE),
        joint_forecast("joint_overdispersed", nb_fit, predicted_loss),
        joint_forecast("joint_continuous_dilution", flow_fit, removal_forecast(TRUE)))
  if (!with_partner) return(previous)
  plateau <- mean(late$total) * c(center, 1 - center)
  rbind(transform(previous, bound = NA), partner_forecasts(train, test, training, plateau, scores))
}

predictions <- list()
middle <- unique(d$vessel[d$start == "middle"])
for (test_start in c("low", "high")) {
  test <- window(unique(d$vessel[d$start == test_start]))
  opposite <- unique(d$vessel[d$start != "middle" & d$start != test_start])
  for (calibrator in middle) {
    remaining <- setdiff(middle, calibrator)
    predictions[[length(predictions) + 1L]] <- evaluate(remaining, test, calibrator, "narrow")
    for (middle_vessel in remaining) {
      for (extreme_vessel in opposite) {
        predictions[[length(predictions) + 1L]] <-
          evaluate(c(middle_vessel, extreme_vessel), test, calibrator, "wide")
      }
    }
  }
}

predictions <- do.call(rbind, predictions)
stopifnot(all(is.finite(predictions$forecast_fraction)))
predictions$fraction_error2 <- (100 * (predictions$forecast_fraction - predictions$observed_fraction))^2
predictions$metA_error2 <- ((predictions$forecast_metA - predictions$observed_metA) / 100)^2
predictions$argC_error2 <- ((predictions$forecast_argC - predictions$observed_argC) / 100)^2
measures <- c("fraction_error2", "metA_error2", "argC_error2")
by_vessel <- aggregate(predictions[measures], predictions[c("design", "model", "vessel", "start")], mean)
by_start <- aggregate(by_vessel[measures], by_vessel[c("design", "model", "start")], mean)
pooled <- transform(aggregate(by_vessel[measures], by_vessel[c("design", "model")], mean), start = "both")
output <- rbind(pooled, by_start)
score_names <- c("fraction_rmse_pp", "metA_rmse_1e8_per_ml", "argC_rmse_1e8_per_ml")
output[measures] <- lapply(output[measures], sqrt)
names(output)[match(measures, names(output))] <- score_names
by_vessel[measures] <- lapply(by_vessel[measures], sqrt)
names(by_vessel)[match(measures, names(by_vessel))] <- score_names
prefix <- if (with_partner) "grandel_partner" else "grandel_joint"
write.csv(output, file.path(args[2L], paste0(prefix, "_scores.csv")), row.names = FALSE)
write.csv(by_vessel, file.path(args[2L], paste0(prefix, "_vessel_scores.csv")), row.names = FALSE)
print(output, row.names = FALSE, digits = 4)
if (with_partner) {
  fits <- unique(subset(predictions, !is.na(bound))[c("start", "design", "model", "calibrator", "training", "bound")])
  stopifnot(!anyDuplicated(fits[c("start", "design", "model", "calibrator", "training")]))
  print(with(fits, table(design, model, bound)))

  count_bounds <- function(z, design) {
    data.frame(model = z$model[1L], design = design, fits = nrow(z), fits_at_bound = sum(z$bound))
  }
  bounds <- rbind(do.call(rbind, lapply(split(fits, fits$model), function(z) count_bounds(z, "both"))),
                  do.call(rbind, lapply(split(fits, fits[c("model", "design")], drop = TRUE),
                                        function(z) count_bounds(z, z$design[1L]))))
  write.csv(bounds, file.path(args[2L], "grandel_partner_bounds.csv"), row.names = FALSE)
  print(bounds, row.names = FALSE)
}
