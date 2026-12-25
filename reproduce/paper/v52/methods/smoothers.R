# Single-input smoothers for noc_cils_spectral_protocol_v01. Base R and stats only.
# A plan depends solely on length and method. Reuse it across inputs of that length.
cils_grid <- function(n, method) {
  stopifnot(is.numeric(n), length(n) == 1L, is.finite(n), n >= 5L,
            n == as.integer(n), is.character(method), length(method) == 1L,
            method %in% c("SG", "WH"))
  if (method == "SG") seq.int(5L, as.integer(n), by = 2L) else 10^(-6 + (0:400)/20)
}

cils_plan <- function(n, method) {
  grid <- cils_grid(n, method)
  n <- as.integer(n)
  plan <- list(n = n, method = method, grid = grid)
  if (method == "SG") {
    # Double precision avoids integer overflow in w^3 for long grids.
    w <- as.double(grid)
    h <- 3 * (3*w^2 - 7) / (4*w*(w^2 - 4))
    plan$df <- 3 + (n - w)*h
    plan$rdf <- n - plan$df
    plan$windows <- lapply(grid, function(width) {
      k <- (width - 1L) %/% 2L
      u <- (-k:k)/k
      q <- qr.Q(qr(cbind(1, u, u*u)))
      list(q = q, kernel = drop(q %*% q[k+1L, ]), k = k)
    })
  } else {
    # Work directly with the rectangular second difference. Its null space
    # contributes exactly two degrees of freedom even at the largest penalty.
    s <- svd(diff(diag(n), differences = 2L), nu = 0L, nv = n-2L)
    plan$v <- s$v
    plan$mu <- s$d^2
    stopifnot(length(plan$mu) == n-2L, all(is.finite(plan$mu)), min(plan$mu) > 0)
    t <- outer(plan$mu, grid)
    plan$a <- t/(1+t)
    plan$rdf <- colSums(plan$a)
    plan$df <- 2 + colSums(1/(1+t))
    plan$coverage <- c(lower = max(plan$a[, 1L]),
                       upper = max(1/(1+t[, length(grid)])))
    if (any(plan$coverage >= 1e-3)) stop("Insufficient WH coverage for this length")
  }
  stopifnot(all(is.finite(plan$df)), all(plan$rdf > 0), all(plan$df > 0),
            all(diff(plan$df) < 0))
  plan
}

cils_residual_input <- function(y, method) {
  # The two filters exactly reproduce affine sequences. Form residuals relative
  # to the endpoint line. SG also reproduces the quadratic through the middle.
  i <- seq_along(y) - 1L
  m <- length(y) - 1L
  z <- y - y[1L] - i*((y[m+1L] - y[1L])/m)
  if (method == "SG") {
    k <- m %/% 2L
    z <- z - (z[k+1L]/(k*(m-k)))*i*(m-i)
  }
  z
}

cils_sg_resid <- function(z, window) {
  n <- length(z)
  k <- window$k
  q <- window$q
  w <- nrow(q)
  left <- seq_len(k)
  right <- n-k + left
  # Only full, centered convolutions are used. Both edge fits use all w points.
  smooth <- as.numeric(stats::filter(z, window$kernel, sides = 2L))
  smooth[left] <- q[left, , drop = FALSE] %*% crossprod(q, z[seq_len(w)])
  smooth[right] <- q[w-k+left, , drop = FALSE] %*% crossprod(q, z[n-w+seq_len(w)])
  z - smooth
}

cils_rank <- function(plan, rss, limits = c(zero = NA_real_, infinite = NA_real_)) {
  n <- plan$n
  t <- plan$grid
  stopifnot(identical(t, cils_grid(n, plan$method)),
            all(lengths(list(rss, plan$df, plan$rdf)) == length(t)))
  score <- (rss/plan$rdf)*(n/plan$rdf)
  ok <- is.finite(rss) & rss >= 0 & is.finite(score) & score >= 0 &
    is.finite(plan$df) & plan$df > 0 & plan$df < n &
    is.finite(plan$rdf) & plan$rdf > 0 &
    abs(plan$rdf + plan$df - n) <= 64*.Machine$double.eps*n
  path <- data.frame(setting_id = seq_along(t), setting = t, df = plan$df,
                     residual_df = plan$rdf, rss = rss, gcv = score,
                     status = ifelse(ok, "valid", "unresolved"))
  if (!all(ok) || (plan$method == "WH" && !all(is.finite(limits)))) {
    stop(structure(list(message = "Incomplete path or diagnostic, no choice made",
                        call = NULL, path = path, limits = limits),
                   class = c("cils_incomplete", "error", "condition")))
  }
  order_id <- order(score, plan$df, -t, method = "radix")
  best <- order_id[1L]
  second <- order_id[2L]
  gap <- score[second] - score[best]
  close <- gap <= 64*.Machine$double.eps*max(abs(score[c(best, second)]))
  edge <- if (best == 1L) "lower" else if (best == length(t)) "upper" else "interior"
  list(path = path, best = best, second = second, gap = gap, close = close,
       boundary = edge, limits = limits, limit_better = limits < score[best])
}

cils_fit <- function(y, plan) {
  stopifnot(is.numeric(y), is.null(dim(y)), !is.object(y), length(y) == plan$n,
            all(is.finite(y)), identical(plan$grid, cils_grid(plan$n, plan$method)))
  y <- as.double(y)
  z <- cils_residual_input(y, plan$method)
  if (plan$method == "SG") {
    stopifnot(length(plan$windows) == length(plan$grid))
    rss <- vapply(plan$windows, function(w) sum(cils_sg_resid(z,w)^2), numeric(1))
    ans <- cils_rank(plan, rss)
    residual <- cils_sg_resid(z, plan$windows[[ans$best]])
  } else {
    b <- drop(crossprod(plan$v, z))
    rss <- drop(crossprod(plan$a^2, b^2))
    # The common factor of lambda cancels in the small-penalty limit.
    limits <- plan$n*c(zero = sum((plan$mu*b)^2)/sum(plan$mu)^2,
                       infinite = sum(b^2)/(plan$n-2)^2)
    ans <- cils_rank(plan, rss, limits)
    residual <- drop(plan$v %*% (plan$a[, ans$best]*b))
  }
  prediction <- y - residual
  stopifnot(length(prediction) == plan$n, all(is.finite(prediction)))
  c(list(method = plan$method, n = plan$n, prediction = prediction,
         setting = plan$grid[ans$best], coverage = plan$coverage), ans)
}
