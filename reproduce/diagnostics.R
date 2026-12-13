# Reproduce the matched comparison and the coverage of the sufficient conditions.
args <- commandArgs(TRUE)
if (length(args) != 2L || !args[1] %in% c("summary", "replay"))
  stop("Usage: Rscript --vanilla reproduce/diagnostics.R summary|replay NEW_DIRECTORY")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (!file.exists(script)) script <- gsub("~+~", " ", script, fixed = TRUE)
root <- dirname(normalizePath(script, mustWork = TRUE))
out <- args[2]
if (file.exists(out) || !dir.exists(dirname(out))) stop("Choose a new directory with an existing parent")
source(file.path(root, "lib", "diagnostic_tables.R"), local = TRUE)
folder <- file.path(root, "data", "diagnostics")
hash <- c(geometry = "f969a9c69c70a9476c58a029f78c8780e3a956b264bd689fd510263919471d5a",
          levels = "462302551277a0e5dc77457217347a9efb62b818560045c52f5de9837142b016",
          losses = "8f45f1b2c9e1bad8c9c8c8d0e4e91939b687d6145e3d645c084b0da00c3b9041",
          inputs = "9342997970b15ca7bd2fb679c644950ddaa4a58d22f681b47153b2303ed965a0")
verified <- function(name, suffix = ".tsv") {
  p <- file.path(folder, paste0(name, suffix))
  stopifnot(file.exists(p), digest::digest(file = p, algo = "sha256") == hash[[name]])
  p
}
saved <- lapply(setNames(names(hash)[1:3], names(hash)[1:3]),
                function(k) read.delim(verified(k), stringsAsFactors = FALSE))
if (args[1] == "replay") {
  pins <- jsonlite::fromJSON(file.path(root, "dependency_pins.json"))
  for (p in intersect(c("wavethresh","Rcpp","RcppArmadillo"), pins$name))
    stopifnot(as.character(packageVersion(p)) == pins$version[pins$name == p])
  stopifnot(requireNamespace("nocurve", quietly = TRUE))
  source(file.path(root, "lib", "diagnostic_replay.R"), local = TRUE)
  rebuilt <- reconstruct(readRDS(verified("inputs", ".rds")))
  # Compare by scientific keys, independently of file order.
  key <- list(geometry = "row", levels = c("input","level"), losses = c("dataset","region"))
  for (k in names(saved)) {
    a <- saved[[k]]
    b <- rebuilt[[k]]
    make_key <- function(z) do.call(paste, z[key[[k]]])
    stopifnot(identical(names(a), names(b)), !anyDuplicated(make_key(b)),
              setequal(make_key(a), make_key(b)))
    b <- b[match(make_key(a), make_key(b)), ]
    for (field in names(a)) {
      if (k == "losses" && is.numeric(a[[field]])) {
        stopifnot(max(abs(a[[field]] - b[[field]])) <= 1e-8)
      } else stopifnot(all(a[[field]] == b[[field]]))
    }
  }
  saved <- rebuilt
}
tab <- paired_report(saved$losses)
coverage <- coverage_report(saved$geometry, saved$levels, saved$losses)
native <- subset(saved$losses, region %in% scenarios)
stopifnot(nrow(native) == 400L, sum(native$a < native$b) == 392L,
          coverage$design$partial_overlap == 4094L,
          coverage$design$C4_background == 1220L,
          coverage$design$levels_with_partial_overlap == 3200L)
all_rows <- subset(coverage$counts, scenario == "All")
stopifnot(all_rows$one_scale_levels == 1606L, all_rows$rows == 821574L,
          all_rows$both_positive == 780128L, all_rows$pass == 3917L,
          all_rows$central == 3675L, all_rows$levels_any == 210L,
          all_rows$levels_full == 0L,
          all(coverage$counts$other == c(99L,44L,93L,6L,242L)))
strength <- do.call(rbind, lapply(scenarios, function(s) {
  x <- native[native$region == s, ]
  data.frame(scenario = s, smaller_NOC = sum(x$a < x$b), median_NOC = median(x$a),
             median_RAW = median(x$b))
}))
stopifnot(dir.create(out, showWarnings = FALSE))
write_tsv <- function(z,name) write.table(z, file.path(out,name), quote = FALSE,
                                         row.names = FALSE, sep = "\t")
writeLines(table_body(tab), file.path(out,"table5.tex"))
write_tsv(tab, "paired_contrasts.tsv")
write_tsv(strength, "strengths.tsv")
write_tsv(coverage$design, "section46_design.tsv")
write_tsv(coverage$counts, "section46_counts.tsv")
writeLines(c(paste("Validated mode", args[1]), R.version.string), file.path(out,"verified.txt"))
cat("Verified Table 5 and Section 4.6 in", args[1], "mode. No estimation or draws.\n")
