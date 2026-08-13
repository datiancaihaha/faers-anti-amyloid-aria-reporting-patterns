v14_script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!length(v14_script_arg)) stop("Cannot infer project root: run an R script with Rscript.")
v14_this_script <- normalizePath(sub("^--file=", "", v14_script_arg[[1L]]), winslash = "/", mustWork = TRUE)
V14_ROOT <- normalizePath(file.path(dirname(v14_this_script), ".."), winslash = "/", mustWork = TRUE)
# The public repository is portable across operating systems and drive letters.

FAERS_RAW_ROOT <- Sys.getenv("ARIA_FAERS_RAW_ROOT", unset = "")
JADER_RAW_ROOT <- Sys.getenv("ARIA_JADER_RAW_ROOT", unset = "")
V14_INPUT_MODE <- tolower(Sys.getenv("ARIA_V14_INPUT_MODE", unset = "snapshot"))
if (V14_INPUT_MODE != "snapshot") stop("This release supports the frozen snapshot analysis mode only; set ARIA_V14_INPUT_MODE=snapshot")

source(file.path(V14_ROOT, "config", "analysis_constants.R"), encoding = "UTF-8")

V14_DIRS <- c(
  file.path(V14_ROOT, "data", "processed"), file.path(V14_ROOT, "data", "audit"),
  file.path(V14_ROOT, "results", "tables"), file.path(V14_ROOT, "results", "figures"),
  file.path(V14_ROOT, "results", "figures", "candidates"), file.path(V14_ROOT, "results", "logs"),
  file.path(V14_ROOT, "provenance")
)
invisible(lapply(V14_DIRS, dir.create, recursive = TRUE, showWarnings = FALSE))
