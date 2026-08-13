if (identical(Sys.getenv("ARIA_V14_USE_RENV", unset = "0"), "1")) {
  if (!requireNamespace("renv", quietly = TRUE)) stop("Install renv, then run renv::restore()")
  renv::load(project = getwd())
}
