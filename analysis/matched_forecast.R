options(digits = 12)
args <- commandArgs(trailingOnly = TRUE)
trials <- if (length(args) >= 1L) as.integer(args[1L]) else 1536L
workers <- if (length(args) >= 2L) as.integer(args[2L]) else 8L
sizes <- if (length(args) >= 3L) as.integer(strsplit(args[3L], ",")[[1L]]) else c(160L, 640L, 1280L)
destination <- if (length(args) >= 4L) args[4L] else "tpb_revision/results"
error_distribution <- if (length(args) >= 5L) match.arg(args[5L], c("five_point", "uniform")) else "five_point"
replication <- if (length(args) >= 6L) match.arg(args[6L], c("main", "few", "proportional")) else "main"
stopifnot(trials > 1L, workers > 0L, all(sizes %in% c(160L, 640L, 1280L)))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (length(script) != 1L) stop("Run with Rscript from the project root.")
analysis_dir <- dirname(normalizePath(script))
source("R/moran_recovery_functions.R")
transition_source <- file.path(analysis_dir, "count_transition.cpp")
Rcpp::sourceCpp(transition_source)
Rcpp::sourceCpp(file.path(analysis_dir, "matched_forecast.cpp"))

kernels_for <- function(N, rates) {
  identity <- diag(N + 1L)
  lapply(rates, function(rate) {
    kernel <- count_transition(identity, rate$plus, rate$minus, 1, TRUE)
    stopifnot(all(is.finite(kernel)), min(kernel) >= 0,
              max(abs(colSums(kernel) - 1)) < 2e-12)
    kernel
  })
}

mean_after_shift <- function(N, rate) {
  fraction <- matrix((0:N)/N)
  count_transition(fraction, rate$plus, rate$minus, 6, FALSE)[1L + round(.7*N), 1L]
}

summarize_size <- function(N) {
  p <- rates_general(N, q=0)
  q <- rates_general(N, q=2)
  aux <- list(plus=sqrt(p$plus*q$plus), minus=sqrt(p$minus*q$minus))
  targets <- vapply(list(p,q), function(rate) mean_after_shift(N,rate), numeric(1))
  gap <- 100 * abs(diff(targets))
  kernels <- kernels_for(N,list(p,q,aux))
  levels <- as.integer(switch(replication,
                              main = sort(unique(c(N/4, N, 4*N, 640))),
                              few = c(1, 8, 40),
                              proportional = c(1, N)))
  error_sd <- round(.01*N)
  uniform_error <- error_distribution == "uniform"
  step <- if (uniform_error) as.integer(round((sqrt(1 + 12*error_sd^2)-1)/2)) else as.integer(error_sd)
  if (uniform_error) error_sd <- sqrt(step*(step+1)/3)
  seed <- 26012026L
  cat(sprintf("N=%d, %d independent sets, maximum %d cultures per set\n", N,trials,max(levels)))
  flush.console()
  scores <- matched_forecast_draws(p$plus,p$minus,q$plus,q$minus,kernels,levels,
                                   step,trials,workers,seed,uniform_error)
  stopifnot(all(is.finite(scores)), min(scores) >= 0)
  mcse <- function(x) sd(x)/sqrt(length(x))
  summaries <- lapply(seq_along(levels), function(i) {
    measures <- lapply(1:3, function(j) {
      columns <- (i-1L)*9L + (j-1L)*3L + 1:3
      scores[,columns,drop=FALSE]
    })
    do.call(rbind,lapply(1:3,function(j) {
      v <- measures[[j]]
      mse <- mean(v[,2L])
      reference <- measures[[1L]]
      reference_mse <- mean(reference[,2L])
      data.frame(
        N=N, cultures=levels[i], ratio=levels[i]/N,
        scheme=c("complete","exact_visits","noisy_visits")[j], trials=trials, seed=seed,
        count_error_sd=error_sd, target_p=targets[1L], target_q=targets[2L],
        midpoint_pp=gap/2,
        test_error=mean(v[,1L]), test_error_mcse=mcse(v[,1L]),
        rmse_pp=gap*sqrt(mse), rmse_mcse_pp=gap*mcse(v[,2L])/(2*sqrt(mse)),
        excess_test_error=mean(v[,1L]-reference[,1L]),
        excess_test_error_mcse=mcse(v[,1L]-reference[,1L]),
        excess_rmse_pp=gap*(sqrt(mse)-sqrt(reference_mse)),
        excess_rmse_mcse_pp=gap*mcse(v[,2L]/sqrt(mse)-reference[,2L]/sqrt(reference_mse))/2,
        mixture_mass=mean(v[,3L]), mixture_mass_mcse=mcse(v[,3L])
      )
    }))
  })
  do.call(rbind,summaries)
}

dir.create(destination,showWarnings=FALSE,recursive=TRUE)
data <- do.call(rbind, lapply(sizes,summarize_size))
stopifnot(all(data$test_error <= .5), all(data$rmse_pp <= data$midpoint_pp),
          all(abs(data$mixture_mass-1) < 6*data$mixture_mass_mcse))
filename <- if (error_distribution == "uniform") {
  "matched_forecast_uniform.csv"
} else if (replication == "few") {
  "matched_forecast_few_cultures.csv"
} else if (replication == "proportional") {
  "matched_forecast_proportional.csv"
} else {
  "matched_forecast.csv"
}
write.csv(data, file.path(destination,filename), row.names=FALSE)
print(data[,c("N","cultures","scheme","test_error","test_error_mcse","rmse_pp","rmse_mcse_pp")],
      row.names=FALSE)
