# Path roots for this repo: config/paths.env, overridden by environment variables of the same name.
# Usage: source(file.path(<repo root>, "config", "repo_paths.R")); repo_path("CONDA_ENVS")
.repo_paths_file <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..", "config", "paths.env"))
  else file.path("config", "paths.env")
}
repo_root <- function() dirname(dirname(.repo_paths_file()))
repo_path <- function(key) {
  v <- Sys.getenv(key, unset = NA)
  if (!is.na(v)) return(v)
  lines <- readLines(.repo_paths_file())
  lines <- trimws(lines[grepl("=", lines) & !grepl("^\\s*#", lines)])
  kv <- setNames(sub("^[^=]*=", "", lines), trimws(sub("=.*$", "", lines)))
  unname(kv[[key]])
}
