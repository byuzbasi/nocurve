rice_scale <- function(y) {
  stopifnot(is.numeric(y),is.null(dim(y)),length(y)>1L,all(is.finite(y)))
  s <- sqrt(sum(diff(y)^2)/(2*(length(y)-1L)))
  stopifnot(is.finite(s),s>0)
  s
}
