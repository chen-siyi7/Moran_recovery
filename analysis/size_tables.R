args <- commandArgs(trailingOnly = TRUE)
destination <- if (length(args) >= 1L) args[1L] else "tpb_revision/manuscript"
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
results <- "tpb_revision/results"
read <- function(name) read.csv(file.path(results, name), colClasses = "character", check.names = FALSE)

num <- function(x, decimals = 2) {
  value <- as.numeric(x)
  value[abs(value) < .5 * 10^(-decimals)] <- 0
  sprintf(paste0("%.", decimals, "f"), value)
}
row_line <- function(values) paste0(paste(values, collapse = " & "), "\\\\")
write_table <- function(filename, lines) {
  path <- file.path(destination, filename)
  previous <- if (file.exists(path)) readLines(path, warn = FALSE) else NULL
  writeLines(lines, path)
  status <- if (is.null(previous)) "new" else if (identical(previous, lines)) "unchanged" else "CHANGED"
  cat(filename, ":", status, "\n")
}

size_labels <- c("equilibrium.exact" = "Equilibrium, exact", "equilibrium.noisy" = "Equilibrium, noisy",
                 "offset.exact" = "Offset from equilibrium", "recovery.exact" = "Recovery, exact",
                 "recovery.noisy" = "Recovery, noisy")
size <- read("size_test_slopes.csv")
size_rows <- vapply(seq_len(nrow(size)), function(i) {
  z <- size[i, ]
  row_line(c(size_labels[[paste(z$arm, z$observed, sep = ".")]], z$cultures, num(z$reference_slope),
             num(z$mean_slope), num(z$slope_bias), z$covered, z$signed_intervals))
}, character(1))
write_table("size_test_table.tex", c(
  "\\setlength{\\tabcolsep}{4pt}",
  "\\begin{tabular}{@{}lrrrrrr@{}}\\toprule",
  "Start and counts & Cultures & Predicted & Mean & Bias & Covered & Sign\\\\\\midrule",
  size_rows, "\\bottomrule", "\\end{tabular}"))

endpoints <- function(z) c(paste0(z$covered, "/", z$trials), paste0(z$positive, "/", z$trials))
budget <- read("recovery_budget_slopes.csv")
exact <- budget[as.integer(budget$cultures_per_size) == 2304L & as.integer(budget$cultures_per_fit) == 48L, ]
noisy <- read("recovery_followup_slopes.csv")
stopifnot(nrow(exact) == 1L, nrow(noisy) == 1L)
percentages <- c(0.5, 1, 1.5, 2)
prefixes <- c("recovery_percent_05", "recovery_percent_10", "recovery_percent_15", "recovery_percent")
comparison <- c(list(list("Exact", "Known", exact), list("SD grows as $\\sqrt{N}$", "Estimated", noisy)),
                Map(function(percentage, prefix) {
                  list(sprintf("SD is %g\\%% of total", percentage), "Estimated", read(paste0(prefix, "_slopes.csv"))[1, ])
                }, percentages, prefixes))
recovery_rows <- vapply(comparison, function(entry) {
  z <- entry[[3]]
  row_line(c(entry[[1]], entry[[2]], num(z$reference_slope), num(z$mean_slope), num(z$slope_bias, 3),
             endpoints(z)))
}, character(1))
write_table("recovery_budget_table.tex", c(
  "\\setlength{\\tabcolsep}{5pt}",
  "\\begin{tabular}{@{}llrrrrr@{}}\\toprule",
  "Counts or error & Turnover & Predicted & Mean & Bias & Covered & Positive\\\\\\midrule",
  recovery_rows, "\\bottomrule", "\\end{tabular}"))
