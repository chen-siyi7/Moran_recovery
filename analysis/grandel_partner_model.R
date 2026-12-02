partner_integrator <- Rcpp::cppFunction('
Rcpp::NumericMatrix integrate_partner(Rcpp::NumericVector initial, Rcpp::NumericVector dt,
                                      Rcpp::NumericVector removal, Rcpp::NumericVector age,
                                      Rcpp::NumericVector par) {
  int n = dt.size();
  Rcpp::NumericMatrix result(n, 2);
  double x = std::log(initial[0]);
  double y = std::log(initial[1]);
  double log_half = par[2];
  auto growth = [log_half](double log_partner, double maximum) {
    return maximum / (1.0 + std::exp(log_half - log_partner));
  };
  double log_ceiling = par[4];
  auto rates = [&](double log_x, double log_y, double adjustment) {
    double relative_density = std::exp(log_x - log_ceiling) + std::exp(log_y - log_ceiling);
    double available = adjustment * std::max(0.0, 1.0 - relative_density);
    return std::make_pair(available * growth(log_y, par[0]), available * growth(log_x, par[1]));
  };
  for (int j = 0; j < n; ++j) {
    double h = dt[j];
    double adjustment = age[j] < 6.0 ? par[3] : 1.0;
    auto k1 = rates(x, y, adjustment);
    auto k2 = rates(x + 0.5 * h * k1.first, y + 0.5 * h * k1.second, adjustment);
    auto k3 = rates(x + 0.5 * h * k2.first, y + 0.5 * h * k2.second, adjustment);
    auto k4 = rates(x + h * k3.first, y + h * k3.second, adjustment);
    x += h * (k1.first + 2.0 * (k2.first + k3.first) + k4.first) / 6.0 - removal[j];
    y += h * (k1.second + 2.0 * (k2.second + k3.second) + k4.second) / 6.0 - removal[j];
    result(j, 0) = std::exp(x);
    result(j, 1) = std::exp(y);
  }
  return result;
}', plugins = "cpp11")

partner_schedule <- function(data, dilution_vessels, max_step = 0.15) {
  elapsed <- round(data$elapsed, 9)
  horizon <- max(elapsed)
  times <- sort(unique(c(0, elapsed, seq(0, horizon, by = max_step),
                         if (horizon > 6) 6,
                         unlist(lapply(logs[dilution_vessels], function(log) {
                           round(log$elapsed[log$elapsed <= horizon + 1e-9], 9)
                         }), use.names = FALSE))))
  removals <- vapply(logs[dilution_vessels], function(log) {
    c(0, log$loss)[findInterval(times, round(log$elapsed, 9)) + 1L]
  }, numeric(length(times)))
  list(initial = data$anchor_total[1L] * c(data$anchor[1L], 1 - data$anchor[1L]),
       dt = diff(times), removal = diff(rowMeans(removals)),
       age = head(times, -1L), observations = match(elapsed, times) - 1L)
}

partner_predict <- function(schedule, par, ceiling = Inf) {
  if (length(par) == 3L) par <- c(par, 1)
  result <- partner_integrator(schedule$initial, schedule$dt, schedule$removal,
                               schedule$age, c(par, log(ceiling)))
  result[schedule$observations, , drop = FALSE]
}

fit_partner_growth <- function(data, schedules, ceiling, early_adjustment = FALSE, plateau = NULL) {
  total <- rowSums(data[total_columns])
  focal <- rowSums(data[focal_columns])
  growth_parameters <- function(par) {
    if (is.null(plateau)) return(par)
    half <- exp(par[2L])
    ratio <- (plateau[2L] / (half + plateau[2L])) / (plateau[1L] / (half + plateau[1L]))
    c(par[1L] * c(1, ratio) / max(1, ratio), par[2L])
  }
  loss <- function(par) {
    predicted <- do.call(rbind, lapply(schedules, partner_predict,
                                       par = growth_parameters(par), ceiling = ceiling))
    -mean(dpois(total, 3 * rowSums(predicted), log = TRUE) +
            dpois(focal, 3 * predicted[, 1L], log = TRUE))
  }
  starts <- expand.grid(metA = c(0.12, 0.36), argC = c(0.12, 0.36),
                        log_half = log(c(1, 25, 200, 1000)))
  lower <- c(0, 0, log(0.1))
  upper <- c(2, 2, log(1e4))
  if (early_adjustment) {
    starts <- rbind(transform(starts, adjustment = 0.5), transform(starts, adjustment = 1.5))
    lower <- c(lower, 0)
    upper <- c(upper, 3)
  }
  if (!is.null(plateau)) {
    starts <- unique(starts[c("metA", "log_half")])
    lower <- lower[-2L]
    upper <- upper[-2L]
  }
  fits <- lapply(seq_len(nrow(starts)), function(i) {
    optim(unlist(starts[i, ], use.names = FALSE), loss, method = "L-BFGS-B",
          lower = lower, upper = upper, control = list(factr = 1e3, maxit = 500))
  })
  fits <- Filter(function(fit) fit$convergence == 0L && is.finite(fit$value), fits)
  stopifnot(length(fits) > 0L)
  fit <- fits[[which.min(vapply(fits, function(fit) fit$value, numeric(1)))]]
  list(par = growth_parameters(fit$par),
       bound = any(pmin(abs(fit$par - lower), abs(fit$par - upper)) < 1e-5))
}

partner_forecasts <- function(train, test, training, plateau, scores) {
  train_vessels <- split(train, train$vessel)
  test_vessels <- split(test, test$vessel)
  train_schedules <- lapply(train_vessels, function(rows) partner_schedule(rows, rows$vessel[1L]))
  test_schedules <- lapply(test_vessels, partner_schedule, dilution_vessels = training)
  test_order <- match(paste(test$vessel, test$visit_h),
                      unlist(lapply(test_vessels, function(rows) paste(rows$vessel, rows$visit_h))))
  train <- do.call(rbind, train_vessels)
  maximum <- max(c(train$anchor_total, train$total))
  models <- c("partner_abundance", "partner_early_adjustment", "partner_higher_ceiling",
              "partner_uncapped", "partner_same_plateau")
  ceilings <- c(2, 2, 4, Inf, 2) * maximum
  results <- lapply(seq_along(models), function(i) {
    fit <- fit_partner_growth(train, train_schedules, ceilings[i], early_adjustment = i == 2L,
                              plateau = if (i == 5L) plateau)
    prediction <- do.call(rbind, lapply(test_schedules, partner_predict,
                                       par = fit$par, ceiling = ceilings[i]))[test_order, ]
    total <- rowSums(prediction)
    stopifnot(all(is.finite(total) & total > 0))
    stopifnot(all(total <= pmax(ceilings[i], test$anchor_total) * (1 + 1e-9)))
    result <- scores(models[i], prediction[, 1L] / total, total)
    result$bound <- fit$bound
    result
  })
  do.call(rbind, results)
}
