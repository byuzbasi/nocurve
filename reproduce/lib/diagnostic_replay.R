# Conditional on the archived priors, working scales and two selected strengths.
# Package internals are those of the checkout used to install nocurve.
kernel <- function(name) getFromNamespace(name, "nocurve")

# Construct the residual coordinate and the energy orthogonal to it.
study_geometry <- function(D, x) {
  pulse <- which(abs(x - .51) < .018)
  stopifnot(length(pulse) == 9L, all(D$active), D$n == 256L, D$N == 512L, D$J == 9L)
  index <- seq_along(D$aa)
  g <- data.frame(row = index, level = (index - 1L) %/% D$N, raw = D$qraw,
                  projected = D$q, away = vapply(index, function(i)
                    all(D$A[i, pulse] == 0) && all(D$B[[i]][, pulse] == 0), logical(1)))
  keep <- which(g$raw > 0 & g$raw == g$projected)
  detail <- lapply(keep, function(i) {
    e <- D$A[i, ] / sqrt(D$aa[i])
    Q <- D$Qraw[[i]]
    pe <- drop(Q %*% crossprod(Q, e))
    kappa <- sum(crossprod(Q, D$A[i, ])^2) / D$aa[i]
    stopifnot(kappa > 0, kappa < 1)
    r <- pe - e * sum(e * pe)
    h <- r/sqrt(sum(r^2))
    v <- drop(crossprod(D$Q[[i]], h))
    stopifnot(abs(sum(e*h)) < 1e-8, max(abs(drop(D$Q[[i]] %*% v) - h)) < 1e-8)
    list(h = h, v = v, kappa = kappa)
  })
  list(g = g, keep = keep, pulse = pulse, h = do.call(rbind, lapply(detail, "[[", "h")),
       v = lapply(detail, "[[", "v"), kappa = vapply(detail, "[[", numeric(1), "kappa"))
}

# Section 4.6. Piecewise right-endpoint rates give the upper Laplace bound.
laplace_upper <- function(k, u, a, nu) {
  left <- offset <- den <- num <- numeric(length(k))
  for (cut in c(4^(-2:2), Inf)) {
    right <- pmax(0, 2*(log(cut) - log(u))/k)
    rate <- if (is.finite(cut)) 1-k + 2*k*pmax(cut,u)/(1+pmax(cut,u)) else 1+k
    coeff <- exp((rate*left - offset)/2)
    mass <- function(t) {
      lo <- left*t
      hi <- right*t
      p <- pchisq(hi,nu) - pchisq(lo,nu)
      tail <- lo > nu
      p[tail] <- pchisq(lo[tail],nu,lower.tail = FALSE) -
        pchisq(hi[tail],nu,lower.tail = FALSE)
      coeff*p/t^(nu/2)
    }
    den <- den + mass(rate)
    num <- num + mass(rate + a)
    if (is.finite(cut)) {
      offset <- offset + rate*(right-left)
      left <- right
    }
  }
  ans <- num/den
  stopifnot(all(is.finite(ans)), all(ans > 0 & ans <= 1))
  ans
}

passes_bound <- function(w, P, k, W, q, kap, eta, central) {
  if (w == 0) return(rep(FALSE, length(W)))
  stopifnot(w > 0, w <= 1, P > 0, P < 1, all(k > 0 & k < 1),
            all(q %in% 2:3), all(W >= 0), all(eta[central] == 0))
  V <- 1-kap
  z <- 2*log(4)*pchisq(W, q, lower.tail = FALSE)
  rho <- ifelse(q == 2, 1, W/(W+1))
  d0 <- sqrt(V)*abs(eta)
  a <- rho*kap/((1+rho*V)*(1+d0/2))
  logC <- z + log(2/(1+rho*V))/2 + eta^2/4 + rho*d0/(1+rho*V)
  tailmix <- (1-w)*(P+4*(1-P))
  u <- ((1-P)*sqrt(1-k)/P) * (tailmix+4*w)/(tailmix+w)
  test <- function(i, nu, limit) {
    logC[i] + log(laplace_upper(k[i], u[i], a[i], nu)) < log(limit)
  }
  # The original checks used strict tests. None of the recorded bounds was a tie.
  pass <- test(seq_along(W), 3, 1/4)
  if (any(central)) pass[central] <- pass[central] | test(which(central), 5, 3/8)
  pass
}

# Reconstruct all four cells from a common fitted prior using the original kernel.
# Neither the mixture fit nor the scalar optimizer is called.
four_actions <- function(f, D) {
  w <- kernel("noc_wd")(c(f$y, rev(f$y)))
  d <- kernel("noc_details")(w)
  check <- kernel("noc_assert")
  check(d, drop(D$A %*% f$y))
  check(f$scale, kernel("ms_sigma")(f$y))
  fits <- lapply(seq_len(D$J), function(j)
    list(index = (j-1L)*D$N + seq_len(D$N), prior = f$prior[[j]]))
  base <- list(d = d, v = f$scale^2*D$aa, fits = fits)
  pair <- function(raw) {
    ctx <- kernel("noc_context")(f$y, f$scale, D, raw)$c
    vapply(c(f$a,f$b), function(strength) {
      t <- kernel("noc_evidence")(base, ctx, D, strength)
      if (strength == (if (raw) f$b else f$a)) {
        score <- kernel("noc_score")(strength, t$log0, t$log1, D$n)
        stopifnot(is.finite(score["kkt"]), score["kkt"] <= 1e-8)
      }
      ans <- kernel("noc_inverse")(w, t$theta, D$n)
      check(ans, drop(D$synthesis %*% t$theta + D$scaling %*% f$y))
      ans
    }, numeric(D$n))
  }
  n <- pair(FALSE)
  r <- pair(TRUE)
  cbind(Na = n[,1], Ra = r[,1], Nb = n[,2], Rb = r[,2])
}

# Freeze the generating scale for the theorem check. The observed fit uses its own scale.
level_rows <- function(id, s, f, D, geometry, eta, sigma = .15) {
  g <- geometry$g
  result <- lapply(1:8, function(level) {
    m <- f$prior[[level+1L]]
    slab <- m$sd[m$pi > 0 & m$sd > 0]
    if (length(slab) != 1L) return(NULL)
    P <- sum(m$pi[m$sd == 0])
    stopifnot(P > 0, P < 1)
    j <- which(g$level[geometry$keep] == level)
    idx <- geometry$keep[j]
    k <- slab^2/(slab^2 + sigma^2*D$aa[idx])
    W <- vapply(j, function(i) {
      z <- drop(crossprod(D$Q[[geometry$keep[i]]], f$y))
      v <- geometry$v[[i]]
      sum((z - v*sum(v*z))^2)/sigma^2
    }, numeric(1))
    central <- s == "C4" & g$away[idx]
    E <- abs(eta[j])
    E[central] <- 0
    stopifnot(all(E[!central] > 0))
    test <- function(w) passes_bound(w, P, k, W, g$raw[idx], geometry$kappa[j], E, central)
    common <- test(f$a) & test(f$b)
    data.frame(input = id, scenario = s, level = level, rows = length(idx),
               positive = length(idx)*(f$a > 0 && f$b > 0),
               common = sum(common), common_central = sum(common & central))
  })
  do.call(rbind, result)
}

reconstruct <- function(z) {
  stopifnot(setequal(names(z$inputs), study_ids), !anyDuplicated(names(z$inputs)),
            identical(names(z$truth), scenarios), length(z$x) == 256L)
  D <- kernel("noc_design")(256L)
  geometry <- study_geometry(D, z$x)
  eta <- lapply(z$truth, function(mu) drop(geometry$h %*% mu)/.15)
  losses <- levels <- list()
  for (id in study_ids) {
    f <- z$inputs[[id]]
    s <- sub("^NMC100_(C[1-4])_R.*$", "\\1", id)
    err <- (four_actions(f,D) - z$truth[[s]])^2
    row <- function(label, i) {
      data.frame(region = label, dataset = id, a = f$a, b = f$b,
                 as.list(colSums(err[i,,drop=FALSE])*1000/D$n), check.names = FALSE)
    }
    loss <- row(s, seq_len(D$n))
    if (s == "C4") loss <- rbind(loss, row("C4_pulse", geometry$pulse),
                                row("C4_rest", -geometry$pulse))
    losses[[id]] <- loss
    levels[[id]] <- level_rows(id,s,f,D,geometry,eta[[s]])
  }
  list(geometry = geometry$g, losses = do.call(rbind, losses),
       levels = do.call(rbind, levels))
}
