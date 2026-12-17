# Obtains the survey files from the INEI portal and writes them in Data/Raw/<year>/<FILE>.sav. From the repository root:
#   Rscript analysis/get_data.R                     downloads the zip files that are missing, to Data/zips
#   Rscript analysis/get_data.R --zips path/to/zips uses zip files already on disk (found by name, in any subfolder)
# Option: --out DIR, another folder for the survey files (then set raw_dir in analysis/paths.local.yaml).
# Every survey file is checked with the SHA-256 of analysis/data_manifest.csv. Files already in place are never replaced.
# The script stops if a file differs: INEI sometimes publishes a file again. With the environment variable
# ENDES_ALLOW_CHANGED=1 it only gives a warning and uses the new file.

args <- commandArgs(trailingOnly = TRUE)
option <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
manifest <- "analysis/data_manifest.csv"
if (!file.exists(manifest)) stop("Run this script from the root of the repository", call. = FALSE)
files <- utils::read.csv(manifest, colClasses = "character")
out_dir <- option("--out", "Data/Raw"); zip_dir <- option("--zips", "Data/zips"); download <- !"--zips" %in% args
sha256 <- function(f) digest::digest(file = f, algo = "sha256")
options(timeout = 1800)

get_zip <- function(url) {
  hit <- list.files(zip_dir, paste0("^", basename(url), "$"), recursive = TRUE, full.names = TRUE)
  if (length(hit)) return(hit[1])
  if (!download) stop(basename(url), " is not in ", zip_dir, call. = FALSE)
  dir.create(zip_dir, recursive = TRUE, showWarnings = FALSE)
  zip <- file.path(zip_dir, basename(url)); part <- paste0(zip, ".part")
  if (utils::download.file(url, part, mode = "wb", quiet = TRUE) != 0) stop("Download failed: ", url, call. = FALSE)
  file.rename(part, zip)
  Sys.sleep(2)                                   # pause between requests to the portal
  zip
}

bad <- character(); allow <- Sys.getenv("ENDES_ALLOW_CHANGED") == "1"
for (i in seq_len(nrow(files))) {
  r <- files[i, ]; id <- paste(r$year, r$module); dir <- file.path(out_dir, r$year)
  old <- list.files(dir, paste0("^", r$module, "[.]sav$"), ignore.case = TRUE, full.names = TRUE)
  if (length(old)) {
    if (sha256(old[1]) != r$sha256) bad <- c(bad, paste(id, "(already in place)"))
    next
  }
  zip <- get_zip(r$url); inside <- utils::unzip(zip, list = TRUE)$Name
  member <- inside[tolower(basename(inside)) == tolower(paste0(r$module, ".sav"))]
  if (length(member) != 1) stop("Expected one ", r$module, ".sav in ", zip, call. = FALSE)
  tmp <- tempfile("endes"); utils::unzip(zip, files = member, exdir = tmp, junkpaths = TRUE)
  f <- file.path(tmp, basename(member))
  if (sha256(f) != r$sha256) { bad <- c(bad, paste(id, "in", basename(zip))); if (!allow) next }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(f, file.path(dir, paste0(r$module, ".sav")))); unlink(tmp, recursive = TRUE)
  message(id, ": extracted and checked")
}
if (length(bad)) {
  msg <- paste("Survey files that differ from those used for the article:", paste(bad, collapse = ", "))
  if (allow) warning(msg, call. = FALSE) else stop(msg, call. = FALSE)
}
message(nrow(files), " survey files ready in ", out_dir)
