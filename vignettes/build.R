# In order to keep the run time of R CMD check down vignettes are pre-built
# To keep the pkgdown site and the package vignettes in sync the "VignetteIndexEntry"
# Has to be specified in both the ".asis" file as well as the ".Rmd" file.
# This is because pkgdown only supports ".Rmd" https://github.com/r-lib/pkgdown/issues/781

devtools::install(dependencies = FALSE)

render_timed <- function(vignette) {
    start <- proc.time()[["elapsed"]]
    on.exit(cat(sprintf(
        "\n%s: %.2f seconds\n",
        vignette,
        proc.time()[["elapsed"]] - start
    )))
    rmarkdown::render(
        input = file.path("./vignettes", paste0(vignette, ".Rmd")),
        output_dir = "./vignettes/",
        output_file = paste0(vignette, ".html")
    )
}

render_timed("quickstart")
render_timed("stat_specs")
render_timed("binary")
render_timed("stat_specs_binary")
render_timed("count")
render_timed("stat_specs_counts")
render_timed("advanced")
render_timed("CondMean_Inference")
render_timed("FAQ")
render_timed("retrieved_dropout")
