install_dependencies <- function(lib = Sys.getenv("R_LIBS_USER"),
                                 repos = "https://cloud.r-project.org") {
    if (!nzchar(lib)) {
        lib <- file.path(path.expand("~"), "R", "library")
    }
    lib <- path.expand(lib)
    dir.create(lib, recursive = TRUE, showWarnings = FALSE)
    .libPaths(c(lib, .libPaths()))
    packages <- c("expm", "deSolve")
    missing <- packages[
        !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
    ]
    if (length(missing)) {
        install.packages(missing, lib = lib, repos = repos)
    }
    invisible(setNames(vapply(packages, function(package) {
        as.character(utils::packageVersion(package))
    }, character(1)), packages))
}

if (sys.nframe() == 0L) {
    install_dependencies()
}
