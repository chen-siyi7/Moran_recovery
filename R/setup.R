required_packages <- c("expm", "deSolve")
missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
    stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}

for (directory in c("results", "cache", "cache/design")) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

save_result <- function(x, name) {
    saveRDS(x, file.path("results", paste0(name, ".rds")), version = 3)
}

clock_seconds <- function() {
    unname(proc.time()["elapsed"])
}

for (file in c("model", "design_information", "design_performance",
               "design_robustness", "recovery")) {
    source(file.path("R", paste0(file, ".R")))
}
