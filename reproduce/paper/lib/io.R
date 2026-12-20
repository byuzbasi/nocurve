script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
if(!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
paper <- dirname(normalizePath(script,mustWork=TRUE))
repo <- dirname(paper)
sha <- function(path) digest::digest(file=path,algo="sha256")
manifest <- read.delim(file.path(paper,"checksums.tsv"),stringsAsFactors=FALSE)
verify <- function(files) {
  pos <- match(files,manifest$path)
  stopifnot(!anyNA(pos))
  for(i in pos) {
    p <- file.path(repo,manifest$path[i])
    if(!file.exists(p)||file.size(p)!=manifest$size[i]||sha(p)!=manifest$sha256[i])
      stop("File verification failed for ",manifest$path[i])
  }
  invisible(TRUE)
}
read_scan <- function(i) {
  stopifnot(length(i)==1L,i %in% c(3L,5:52))
  f <- sprintf("paper/scans/Scan%03d.thz",i)
  verify(f)
  z <- read.table(file.path(repo,f),skip=5L,header=FALSE,col.names=c("ps","volts"))
  stopifnot(identical(dim(z),c(267L,2L)),all(is.finite(as.matrix(z))),all(diff(z$ps)>0))
  z
}
