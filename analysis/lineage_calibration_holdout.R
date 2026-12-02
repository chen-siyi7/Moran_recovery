options(digits = 15)
source_dir <- "tpb_revision/data/kaznatcheev_2019"
summary_path <- "tpb_revision/results/lineage_balance_summary.json"
output_path <- "tpb_revision/results/lineage_calibration_holdout.csv"
stopifnot(dir.exists(source_dir), file.exists(summary_path))

provenance <- jsonlite::fromJSON(file.path(source_dir, "provenance.json"))
snapshot <- file.path(source_dir, provenance$snapshot)
stopifnot(identical(digest::digest(file = snapshot, algo = "sha256"), provenance$sha256))

members <- utils::unzip(snapshot, list = TRUE)$Name
member <- function(suffix) {
  hit <- members[endsWith(members, suffix)]
  stopifnot(length(hit) == 1L)
  hit
}
read_member_raw <- function(path) {
  size <- utils::unzip(snapshot, list = TRUE)
  n <- size$Length[size$Name == path]
  con <- unz(snapshot, path, open = "rb")
  on.exit(close(con))
  readBin(con, "raw", n = n)
}

read_npy <- function(bytes) {
  stopifnot(identical(bytes[1:6], as.raw(c(0x93, 0x4e, 0x55, 0x4d, 0x50, 0x59))))
  major <- as.integer(bytes[7])
  if (major == 1L) {
    header_len <- readBin(bytes[9:10], "integer", size = 2, signed = FALSE, endian = "little")
    start <- 11L
  } else {
    header_len <- readBin(bytes[9:12], "integer", size = 4, endian = "little")
    start <- 13L
  }
  header <- rawToChar(bytes[start:(start + header_len - 1L)])
  descr <- sub(".*'descr': *'([^']+)'.*", "\\1", header)
  stopifnot(grepl("'fortran_order': *False", header))
  shape <- as.integer(strsplit(sub(".*'shape': *\\(([^)]*)\\).*", "\\1", header), ", *")[[1]])
  shape <- shape[!is.na(shape)]
  data <- bytes[(start + header_len):length(bytes)]
  n <- prod(shape)
  values <- switch(descr,
    "<f8" = readBin(data, "double", n = n, size = 8, endian = "little"),
    "<i8" = {

      words <- matrix(readBin(data, "integer", n = 2L * n, size = 4, endian = "little"), nrow = 2)
      low <- as.numeric(words[1, ])
      low[low < 0] <- low[low < 0] + 2^32
      value <- as.numeric(words[2, ]) * 2^32 + low
      stopifnot(all(abs(value) < 2^53))
      value
    },
    stop("Unsupported dtype ", descr))
  stopifnot(length(values) == n)

  aperm(array(values, dim = rev(shape)), rev(seq_along(shape)))
}

read_layout <- function(text, name) {
  start <- regexpr(paste0("\n", name, " *= *np\\.array\\("), text)
  stopifnot(start > 0)
  chars <- strsplit(substring(text, start + attr(start, "match.length")), "")[[1]]
  depth <- 0L
  for (i in seq_along(chars)) {
    if (chars[i] == "[") depth <- depth + 1L
    if (chars[i] == "]") {
      depth <- depth - 1L
      if (depth == 0L) break
    }
  }
  stopifnot(depth == 0L)
  literal <- paste(chars[1:i], collapse = "")
  literal <- gsub("np\\.NaN", "null", literal)
  literal <- gsub(",\\s*\\]", "]", literal)
  value <- jsonlite::fromJSON(literal, simplifyMatrix = TRUE)
  storage.mode(value) <- "double"
  value
}

layout_text <- rawToChar(read_member_raw(member("/Processed/DataLoad.py")))
parental <- read_layout(layout_text, "propP")
drug <- read_layout(layout_text, "drugV")
fibroblasts <- read_layout(layout_text, "fibroV")
resistant_raw <- read_npy(read_member_raw(member("/Processed/red_all.npy")))
sensitive_raw <- read_npy(read_member_raw(member("/Processed/green_all.npy")))
timestamps <- read_npy(read_member_raw(member("/Processed/time_all.npy")))

stamp <- ISOdatetime(timestamps[, 1], timestamps[, 2], timestamps[, 3],
                     timestamps[, 4], timestamps[, 5], timestamps[, 6], tz = "UTC")
hours <- as.numeric(difftime(stamp, stamp[1], units = "hours"))
stopifnot(identical(dim(parental), c(14L, 22L)), identical(dim(drug), dim(parental)),
          identical(dim(fibroblasts), dim(parental)),
          identical(dim(sensitive_raw), c(length(hours), dim(parental))),
          identical(dim(resistant_raw), dim(sensitive_raw)))

index_at <- function(hour) max(which(trunc(hours) == hour))

frame <- function(array3, t) array3[t, , ]

align_channels <- function(shares) {
  calibration <- !is.na(shares) & ((shares >= 0.1 & shares <= 0.9) | shares == 0 | shares == 1)
  fit_channel <- function(signal, seeded) {
    coef <- unname(stats::lm.fit(cbind(1, seeded[calibration]), frame(signal, 1)[calibration])$coefficients)
    intercept <- coef[1]; slope <- coef[2]
    stopifnot(slope > 0)
    area <- 2000 * (signal - intercept) / slope
    area[area < 0] <- 0
    list(area = area, slope = slope, background = intercept)
  }
  s <- fit_channel(sensitive_raw, shares)
  r <- fit_channel(resistant_raw, 1 - shares)
  list(sensitive = s$area, resistant = r$area,
       coefficients = c(sensitive_slope = s$slope, sensitive_background = s$background,
                        resistant_slope = r$slope, resistant_background = r$background))
}

predict_one_mixture <- function(design, outcome, mixtures, mixture) {
  held_out <- mixtures == mixture
  fit <- stats::lm.fit(design[!held_out, , drop = FALSE], outcome[!held_out])
  stopifnot(fit$rank == ncol(design))
  drop(design[held_out, , drop = FALSE] %*% fit$coefficients)
}

predict_held_out <- function(design, outcome, mixtures) {
  forecast <- numeric(length(outcome))
  for (m in sort(unique(mixtures))) {
    forecast[mixtures == m] <- predict_one_mixture(design, outcome, mixtures, m)
  }
  forecast
}

nearest_comparable_area <- function(log_area, share, mixtures) {
  eligible <- outer(mixtures, mixtures, "!=") & abs(outer(share, share, "-")) >= 0.2
  gap <- abs(outer(log_area, log_area, "-"))
  gap[!eligible] <- Inf
  expm1(apply(gap, 1, min))
}

mixed <- !is.na(parental) & parental %in% c(0.1, 0.2, 0.4, 0.6, 0.8, 0.9)
arms <- c(vehicle = 0, alectinib = 1)
start <- index_at(24)
end <- index_at(96)
rmse <- function(x) sqrt(mean(x))

whole <- align_channels(parental)
stored <- jsonlite::fromJSON(summary_path, simplifyVector = FALSE)
check <- function(r, p, label) {
  if (abs(r - p) > 1e-9 * max(1, abs(p))) stop(sprintf("%s: R %.12g vs Python %.12g", label, r, p))
}
check(whole$coefficients[["sensitive_slope"]], stored$area_calibration$sensitive$slope, "sensitive slope")
check(whole$coefficients[["sensitive_background"]], stored$area_calibration$sensitive$background, "sensitive background")
check(whole$coefficients[["resistant_slope"]], stored$area_calibration$resistant$slope, "resistant slope")
check(whole$coefficients[["resistant_background"]], stored$area_calibration$resistant$background, "resistant background")

rows <- list()
for (arm in names(arms)) {
  wells <- mixed & fibroblasts == 1 & drug == arms[[arm]]
  mixtures <- parental[wells]
  stopifnot(identical(as.vector(table(mixtures)), rep(6L, 6)))
  future_total <- (frame(whole$sensitive, end) + frame(whole$resistant, end))[wells]
  outcome <- log(future_total)
  s0 <- frame(whole$sensitive, start)[wells]
  r0 <- frame(whole$resistant, start)[wells]
  total0 <- s0 + r0
  share <- r0 / total0
  log_start <- log(total0)
  baseline <- cbind(1, log_start)
  pooled_err <- (predict_held_out(baseline, outcome, mixtures) - outcome)^2
  lineage_err <- (predict_held_out(cbind(baseline, share), outcome, mixtures) - outcome)^2
  growth_total <- predict_held_out(cbind(s0, r0), future_total, mixtures)
  stopifnot(all(growth_total > 0))
  separate_err <- (log(growth_total) - outcome)^2
  nearest <- nearest_comparable_area(log_start, share, mixtures)

  py <- Filter(function(e) e$arm == arm && e$start_hour == 24, stored$lung_coculture)[[1]]
  check(rmse(pooled_err), py$pooled_rmse, paste(arm, "all-well pooled RMSE"))
  check(rmse(lineage_err), py$lineage_rmse, paste(arm, "all-well lineage RMSE"))
  for (tol in c(0.03, 0.05, 0.10)) {
    keep <- nearest <= tol
    py_tol <- Filter(function(e) abs(e$relative_area_tolerance - tol) < 1e-12,
                     py$similar_starting_cancer_area)[[1]]
    stopifnot(sum(keep) == py_tol$wells)
    check(rmse(pooled_err[keep]), py_tol$pooled_rmse, paste(arm, tol, "pooled"))
    check(rmse(lineage_err[keep]), py_tol$lineage_rmse, paste(arm, tol, "lineage"))
    check(rmse(separate_err[keep]), py_tol$separate_growth_rmse, paste(arm, tol, "separate"))
    rows[[length(rows) + 1L]] <- data.frame(
      calibration = "whole plate", arm = arm, area_tolerance = tol, wells = sum(keep),
      area_alone_rmse = rmse(pooled_err[keep]), resistant_share_rmse = rmse(lineage_err[keep]),
      separate_growth_rmse = rmse(separate_err[keep]))
  }
}
cat("Whole-plate calibration matches the stored Python results.\n")

for (arm in names(arms)) {
  wells <- mixed & fibroblasts == 1 & drug == arms[[arm]]
  mixtures <- parental[wells]
  for (tol in c(0.03, 0.05, 0.10)) {
    errors <- NULL
    for (m in sort(unique(mixtures))) {
      shares <- parental
      shares[!is.na(shares) & shares == m] <- NA
      split <- align_channels(shares)
      total0 <- (frame(split$sensitive, start) + frame(split$resistant, start))[wells]
      share <- frame(split$resistant, start)[wells] / total0
      log_start <- log(total0)
      outcome <- log((frame(split$sensitive, end) + frame(split$resistant, end))[wells])
      area_only <- cbind(1, log_start)
      test <- mixtures == m
      comparable <- nearest_comparable_area(log_start, share, mixtures)[test] <= tol
      e_area <- (predict_one_mixture(area_only, outcome, mixtures, m) - outcome[test])^2
      e_share <- (predict_one_mixture(cbind(area_only, share), outcome, mixtures, m) - outcome[test])^2
      errors <- rbind(errors, cbind(e_area, e_share)[comparable, , drop = FALSE])
    }
    rows[[length(rows) + 1L]] <- data.frame(
      calibration = "refitted per split", arm = arm, area_tolerance = tol, wells = nrow(errors),
      area_alone_rmse = rmse(errors[, 1]), resistant_share_rmse = rmse(errors[, 2]),
      separate_growth_rmse = NA_real_)
  }
}

results <- do.call(rbind, rows)
results$reduction_percent <- 100 * (1 - results$resistant_share_rmse / results$area_alone_rmse)
write.csv(results, output_path, row.names = FALSE)
print(results, row.names = FALSE, digits = 4)
