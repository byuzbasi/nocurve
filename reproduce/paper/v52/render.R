# Render saved results. No statistical fitting, random draws or network calls.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || length(args)>2L || !args[1L] %in% c("check","render","verify") ||
    length(args) != if(args[1L]=="check") 1L else 2L)
    stop("Usage: render.R check | render NEW_DIR | verify EXISTING_DIR")
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
here <- dirname(normalizePath(script,mustWork=TRUE))
paper <- dirname(here)
data <- file.path(here,"data")
study <- file.path(paper,"saved")
options(stringsAsFactors=FALSE, OutDec=".", digits=7)
for (pkg in c("digest","knitr","kableExtra"))
  if (!requireNamespace(pkg,quietly=TRUE)) stop("Missing dependency: ",pkg)
sha <- function(path) digest::digest(file=path,algo="sha256")
assert_files <- function(root,manifest) {
  stopifnot(nrow(manifest)>0L,!anyDuplicated(manifest$path),!anyNA(manifest))
  for (i in seq_len(nrow(manifest))) {
    f <- file.path(root,manifest$path[i])
    if (!file.exists(f) || file.size(f)!=manifest$size[i] || sha(f)!=manifest$sha256[i])
      stop("File differs from the reference: ",manifest$path[i])
  }
}
legacy <- read.delim(file.path(paper,"checksums.tsv"))
assert_files(dirname(paper),legacy[grepl("^paper/(saved/|scans/|design[.]tsv$)",legacy$path),])
manifest <- read.delim(file.path(here,"checksums.tsv"))
assert_files(here,manifest)
expected <- read.delim(file.path(here,"expected.tsv"))
stopifnot(nrow(expected)==9L, sum(endsWith(expected$path,".tex"))==7L,
          sum(endsWith(expected$path,".eps"))==2L)
expected$path <- basename(expected$path)
source(file.path(here,"validate.R"),local=new.env(parent=globalenv()))
cat("Checked stored comparisons, common peak sets and scan roles. No fits or draws.\n")
if (args[1]=="check") quit(save="no",status=0)
dest <- args[2]
if (args[1]=="render") {
  if (file.exists(dest) || !dir.exists(dirname(dest))) stop("Choose a new output path in an existing directory.")
  stopifnot(dir.create(dest))
  for (file in c("paired.R","tables.R","figures.R"))
    source(file.path(here,file),local=new.env(parent=globalenv()))
  stopifnot(setequal(list.files(dest), c(expected$path,"coverage.csv","pairs.csv")))
  cat("Rendered Tables 2-8 and both EPS figures. Table 1 describes the estimators.\n")
} else {
  assert_files(dest,expected)
  cat("Seven LaTeX tables and two EPS figures match the article byte for byte.\n")
}
