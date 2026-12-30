library(targets)
# Scripts share objects. Keep them in a single R session, and track files only.
list(
  tar_target(scripts, c("run_pipeline.R", list.files("R", full.names = TRUE)),
             format = "file", cue = tar_cue(mode = "always")),
  tar_target(inputs, list.files("data/raw", recursive = TRUE, full.names = TRUE),
             format = "file", cue = tar_cue(mode = "always")),
  tar_target(analysis, {
    stopifnot(length(scripts) > 0, length(inputs) > 0)
    source("run_pipeline.R", local = TRUE)
    list.files("results", full.names = TRUE, recursive = TRUE)
  }, format = "file")
)
