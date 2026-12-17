# Compares the results in results/ with the published ones (those of a git version, HEAD by default), number by
# number, with a relative tolerance of 1e-6. From the repository root:
#   Rscript analysis/check_results.R [git version]
ref <- c(commandArgs(trailingOnly = TRUE), "HEAD")[1]
files <- system2("git", c("ls-tree", "-r", "--name-only", ref, "results"), stdout = TRUE)
files <- files[grepl("[.]csv$", files)]
stopifnot(length(files) > 0)
read <- function(x) utils::read.csv(x, colClasses = "character", check.names = FALSE, encoding = "UTF-8")
same <- function(a, b) {
  if (!identical(dim(a), dim(b)) || !identical(names(a), names(b))) return("different shape")
  x <- unlist(a, use.names = FALSE); y <- unlist(b, use.names = FALSE)
  nx <- suppressWarnings(as.numeric(x)); ny <- suppressWarnings(as.numeric(y))
  num <- !is.na(nx) & !is.na(ny); txt <- !num
  d <- abs(nx[num] - ny[num]); bad <- sum(d > 1e-6 * pmax(abs(ny[num]), 1e-3)) + sum(!mapply(identical, x[txt], y[txt]))
  if (bad) sprintf("%d cells differ (largest difference %.1e)", bad, max(d, 0)) else "ok"
}
out <- vapply(files, function(f) {
  if (!file.exists(f)) return("missing")
  tmp <- tempfile(); on.exit(unlink(tmp))
  system2("git", c("show", shQuote(paste0(ref, ":", f))), stdout = tmp)
  same(read(f), read(tmp))
}, "")
cat(sprintf("%-60s %s\n", names(out)[out != "ok"], out[out != "ok"]), sep = "")
cat(sprintf("%d of %d result files match %s\n", sum(out == "ok"), length(out), ref))
if (any(out != "ok")) quit(status = 1)
