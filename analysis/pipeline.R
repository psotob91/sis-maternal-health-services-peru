# Functions used by _targets.R

SHARED <- file.path("analysis/R", c("00_setup.R", "m1_data.R", "m2_helpers.R", "mest_functions.R"))
MODULES <- c("REC0111", "REC21", "REC41", "REC42", "RE516171", "RECH1", "RECH23", "REC94")

raw_config <- function() {
  e <- new.env(); suppressPackageStartupMessages(sys.source("analysis/R/00_setup.R", envir = e)); e
}

# Survey files used by the analysis: the .SAV files, or the ZIP files of the INEI portal
raw_data_files <- function() {
  e <- raw_config()
  if (e$RAW_FORMAT == "zip_vault")
    return(unlist(lapply(e$YEARS, function(y) list.files(file.path(e$RAW_DIR, y, "portal"), "[.]zip$", full.names = TRUE))))
  unlist(lapply(e$YEARS, function(y) vapply(MODULES, function(m) e$endes_file(y, m), "")))
}

# Compares the .SAV files with the checksums of the files used for the article. INEI may replace the files of its
# portal: a different file stops the pipeline unless ENDES_ALLOW_CHANGED=1.
check_raw_data <- function(files, manifest) {
  e <- raw_config(); man <- utils::read.csv(manifest, colClasses = c(sha256 = "character"))
  sav <- mapply(function(y, m) e$endes_file(y, m), man$year, man$module)
  sha <- vapply(sav, function(f) digest::digest(file = f, algo = "sha256"), "")
  bad <- sha != man$sha256
  if (any(bad)) {
    msg <- paste("Survey files that differ from those used for the article:", paste(man$year[bad], man$module[bad], collapse = ", "))
    if (Sys.getenv("ENDES_ALLOW_CHANGED") == "1") warning(msg) else stop(msg, call. = FALSE)
  }
  data.frame(man[c("year", "module")], sha256 = unname(sha), ok = !bad)      # the steps depend on the checksums
}

# Versions of R and of the packages that a step uses (those called by its script and the shared functions, with their
# dependencies)
used_package_versions <- function(files, ip) {
  src <- sub("#.*", "", unlist(lapply(files, readLines, encoding = "UTF-8", warn = FALSE)))
  get <- function(p) unlist(regmatches(src, gregexpr(p, src, perl = TRUE)))
  pk <- unique(c(get("(?<=library\\()[A-Za-z][A-Za-z0-9.]*"), get("(?<=requireNamespace\\(\")[A-Za-z][A-Za-z0-9.]*"),
                 get("[A-Za-z][A-Za-z0-9.]*(?=::)")))
  dep <- unlist(tools::package_dependencies(pk, db = ip, which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE))
  all <- sort(intersect(unique(c(pk, dep)), rownames(ip)))
  c(R = as.character(getRversion()), ip[match(all, rownames(ip)), "Version"])
}

# Runs one script in a clean R session and returns the files that it wrote
run_step <- function(script, name, ...) {
  dirs <- c("results", "analysis/data"); log <- file.path("analysis/logs", paste0(name, ".log"))
  dir.create("analysis/logs", showWarnings = FALSE)
  stamp <- function() {
    f <- list.files(dirs, recursive = TRUE, full.names = TRUE)
    stats::setNames(as.numeric(file.mtime(f)), f)
  }
  before <- stamp()
  callr::rscript(script, stdout = log, stderr = "2>&1", show = FALSE)     # stops if the script fails
  after <- stamp()
  out <- names(after)[is.na(before[names(after)]) | before[names(after)] != after]
  if (!length(out)) stop(script, " wrote no files")
  sort(out)
}

# Three targets per step: the script file, the versions of the packages it uses, and its outputs.
# The dependencies are the symbols in the command. The versions are read when the pipeline is defined and written in the
# command, so that targets sees a change of version as a change of the command.
step_targets <- function(name, steps, ip = utils::installed.packages()) {
  s <- steps[[name]]; code <- paste0(name, "_script"); pkgs <- paste0(name, "_packages")
  deps <- c("shared_code", pkgs, if (s[[3]]) "raw_check", s[[2]])
  list(
    targets::tar_target_raw(code, file.path("analysis/R", s[[1]]), format = "file"),
    targets::tar_target_raw(pkgs, as.call(c(quote(c), as.list(used_package_versions(c(file.path("analysis/R", s[[1]]), SHARED), ip))))),
    targets::tar_target_raw(name, as.call(c(list(quote(run_step), as.symbol(code), name), lapply(deps, as.symbol))),
                            format = "file")
  )
}
