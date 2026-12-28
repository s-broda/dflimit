# tools/start-ref-subset.R: copy a subset of the reference values of the starts, of the weighted first observation and of
# the point-optimal statistic under a stationary start, c/test/start_ref.txt of dflimit-matlab, into
# tests/testthat/ref/start_ref.txt.
#
#   Rscript tools/start-ref-subset.R /path/to/dflimit-matlab
#
# c/test/start_ref.txt holds the values of the Julia engine (DFLimit.jl, written by c/test/start_ref.jl, whose header has
# the tags) that the C test c/dfl_test_start.c checks, 13,747 of them. Kept here: the first line of each combination of
#   - the function (the tag; not T, the point t_* of the engine, which the R interface does not reach),
#   - the statistic (one-step, GLS, detrending first, GLS with the first observation weighted), the start and the regimes
#     (none, two regimes, eight regimes, the engine's transform by two sweeps),
#   - how the trend functions behave at the origin (a constant in the span, another continuous function that is one there,
#     all zero there; a level present only before a break), for the distribution function,
#   - c0 zero or not (without regimes),
#   - a value, a refusal (one for each function and message) or a NaN,
# and the designs and the paths that these lines use. The lines are copied unchanged, in their order; the first line of the
# output names the source, the commit of the checkout and the last commit that changed the file. Only reads the checkout.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("usage: Rscript tools/start-ref-subset.R /path/to/dflimit-matlab")
up <- normalizePath(args[1])
src <- file.path(up, "c", "test", "start_ref.txt")
if (!file.exists(src)) stop(up, " does not look like a dflimit-matlab checkout (no c/test/start_ref.txt)")
if (!file.exists("DESCRIPTION")) stop("run from the package root")
l <- readLines(src)
l <- l[!startsWith(l, "#") & nzchar(l)]
w <- strsplit(l, " ", fixed = TRUE)
tag <- vapply(w, `[`, "", 1L)
id <- as.integer(vapply(w, `[`, "", 2L))
# (the base designs 1 to 14 of start_ref.jl; + 20 detrending first, + 40 the first observation weighted)
origin <- c("zero", "constant", "constant", "one", "zero", "zero", "constant", "constant", "one", "one", "level", "level",
            "constant", "constant")
key <- function(i) {
  if (tag[i] %in% c("D", "V", "T")) return(NA_character_)
  v <- w[[i]]
  bad <- if (grepl(" ERR | ", l[i], fixed = TRUE)) {
    # (the message without its numbers and the names of the designs)
    m <- sub(".* ERR \\| ", "", l[i])
    m <- if (grepl("the computed distribution function is", m, fixed = TRUE) || startsWith(m, "other:")) "range check" else gsub("[-0-9.]+", "", m)
    return(paste(if (startsWith(tag[i], "P")) tag[i] else "law", if (startsWith(tag[i], "P")) "" else v[3] != "0", substr(m, 1L, 90L)))
  } else if (grepl(" NaN$", l[i])) "NaN" else ""
  if (startsWith(tag[i], "P")) {
    # (against -10, or the first alternative of the line)
    if (tag[i] != "PE" && v[5] != "-10") return(NA_character_)
    if (!(id[i] %in% c(42L, 47L, 54L))) return(NA_character_)
    return(paste(tag[i], v[3], id[i] == 42L))
  }
  stat <- if (id[i] > 40L) "weighted" else if (id[i] > 20L) "first" else if (v[6] != "NaN") "GLS" else "one-step"
  vid <- v[3]
  if (vid == "3") return(NA_character_)
  if (bad == "NaN") return(paste("NaN", stat, vid != "0"))
  c0 <- v[7] != "0"
  if (tag[i] == "F") {
    if (vid != "0" && c0) return(NA_character_)
    paste("F", stat, v[4], vid, c0, if (vid == "0" && !c0) origin[(id[i] - 1L) %% 20L + 1L])
  } else if (tag[i] == "f") {
    if (vid != "0" && c0) NA_character_ else paste("f", stat, v[4], vid)
  } else {
    paste(tag[i], stat, v[4], vid)
  }
}
k <- vapply(seq_along(l), key, "")
keep <- !is.na(k) & !duplicated(k)
ids <- unique(id[keep])
vids <- setdiff(unique(vapply(w[keep & !startsWith(tag, "P")], `[`, "", 3L)), "0")
keep <- keep | (tag == "D" & id %in% ids) | (tag == "V" & as.character(id) %in% vids)
git <- function(...) {
  tryCatch(system2("git", c("--no-optional-locks", "-C", shQuote(up), ...), stdout = TRUE), error = function(e) "unknown")
}
head_commit <- git("rev-parse", "--short", "HEAD")
file_commit <- git("log", "-1", "--format=%h", "--", "c/test/start_ref.txt")
head <- sprintf(paste("# %d of the %d lines of c/test/start_ref.txt of dflimit-matlab (checkout %s, the file as of %s; Julia",
                      "reference values of c/test/start_ref.jl), chosen by tools/start-ref-subset.R; the format is described in",
                      "c/test/start_ref.jl"), sum(keep), length(l), head_commit, file_commit)
out <- file.path("tests", "testthat", "ref", "start_ref.txt")
writeLines(c(head, l[keep]), out)
cat(sprintf("wrote %s: %d lines (designs %d, paths %d, values %d, refusals %d) from %s at %s (file %s)\n", out, sum(keep),
            sum(keep & tag == "D"), sum(keep & tag == "V"), sum(keep & !(tag %in% c("D", "V")) & !grepl(" ERR | ", l, fixed = TRUE)),
            sum(keep & grepl(" ERR | ", l, fixed = TRUE)), src, head_commit, file_commit))
