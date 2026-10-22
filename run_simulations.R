run_simulations <- function(groups = "example", root = ".") {
    root <- normalizePath(root, mustWork = TRUE)
    original_directory <- getwd()
    on.exit(setwd(original_directory), add = TRUE)
    setwd(root)
    information <- c("run_information", "run_design", "run_information_scale",
                     "run_near_equilibrium")
    design <- c("run_design", "run_design_performance", "run_design_robustness",
                "run_design_stress", "run_design_domain")
    recovery <- c("run_recovery_prediction", "run_recovery_budget",
                  "refine_recovery_intervals", "run_recovery_transfer",
                  "refine_recovery_grid", "refine_recovery_transfer",
                  "run_recovery_held_sensitivity")
    available <- list(example = "run_example", information = information,
                      design = design, recovery = recovery,
                      all = unique(c(information, design, recovery)))
    unknown <- setdiff(groups, names(available))
    if (length(unknown)) {
        stop("Choose from: ", paste(names(available), collapse = ", "))
    }
    stages <- unique(unlist(available[groups], use.names = FALSE))
    executable <- file.path(R.home("bin"), "Rscript")
    for (stage in stages) {
        cat("Running", stage, "\n")
        status <- system2(executable,
                          c("--vanilla", shQuote(file.path("simulations", paste0(stage, ".R")))))
        if (status != 0L) {
            stop("Simulation failed: ", stage)
        }
    }
    invisible(stages)
}

if (sys.nframe() == 0L) {
    arguments <- commandArgs(trailingOnly = FALSE)
    file_argument <- arguments[startsWith(arguments, "--file=")]
    root <- if (length(file_argument)) {
        dirname(normalizePath(sub("^--file=", "", file_argument[1L])))
    } else {
        getwd()
    }
    groups <- commandArgs(trailingOnly = TRUE)
    if (!length(groups)) {
        groups <- "example"
    }
    run_simulations(groups, root)
}
