# Paired summaries of the two orders in equation (37).
scenarios <- paste0("C", 1:4)
study_ids <- paste0("NMC100_", rep(scenarios, 100), "_R", rep(1:100, each = 4))
regions <- c(scenarios, "C4_pulse", "C4_rest")
actions <- c("Na", "Ra", "Nb", "Rb")

contrasts_for <- function(x) {
  ga <- x$Na - x$Ra
  gb <- x$Nb - x$Rb
  sn <- x$Na - x$Nb
  sr <- x$Ra - x$Rb
  z <- data.frame(G = (ga + gb)/2, P = (sn + sr)/2, Total = x$Na - x$Rb,
                  G_at_a = ga, G_at_b = gb, S_in_N = sn, S_in_R = sr)
  stopifnot(max(abs(z$G + z$P - z$Total)) < 1e-10)
  z
}

paired_report <- function(x) {
  ids <- paste0("NMC100_", rep(sub("_.*", "", regions), each = 100), "_R", 1:100)
  key <- paste(x$region, x$dataset)
  expected <- paste(rep(regions, each = 100), ids)
  stopifnot(!anyDuplicated(key), setequal(key, expected))
  x <- x[match(expected, key), ]
  stopifnot(all(is.finite(as.matrix(x[, c("a", "b", actions)]))),
            all(x$a >= 0 & x$a <= 1 & x$b >= 0 & x$b <= 1),
            all(as.matrix(x[actions]) >= 0))
  block <- function(g) x[x$region == g, ]
  pulse <- block("C4_pulse")
  rest <- block("C4_rest")
  for (v in c("a","b")) {
    stopifnot(identical(block("C4")[[v]], pulse[[v]]), identical(pulse[[v]], rest[[v]]))
  }
  stopifnot(max(abs(as.matrix(block("C4")[actions] - pulse[actions] - rest[actions]))) < 1e-10)
  tab <- do.call(rbind, lapply(regions, function(g) {
    y <- contrasts_for(block(g))
    data.frame(region = g, term = names(y), mean = colMeans(y),
               MCSE = vapply(y, sd, numeric(1))/sqrt(nrow(y)), row.names = NULL)
  }))
  full <- tab[tab$region %in% scenarios, ]
  avg <- do.call(rbind, lapply(split(full, full$term), function(y) {
    stopifnot(nrow(y) == 4L)
    data.frame(region = "Equal mean", term = y$term[1],
               mean = mean(y$mean), MCSE = sqrt(sum(y$MCSE^2))/4)
  }))
  rbind(tab, avg)
}

table_body <- function(z) {
  lines <- vapply(c(scenarios, "Equal mean"), function(g) {
    row <- z[z$region == g, ]
    row <- row[match(c("G","P","Total"), row$term), ]
    paste0(paste(c(g, sprintf("$%.5f$ (%.5f)", row$mean, row$MCSE)),
                 collapse = " & "), "\\\\")
  }, character(1))
  c("\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}lrrr@{}}",
    "\\toprule", "Curve & Projection $G$ & Strength $P$ & Total $G+P$\\\\",
    "\\midrule", lines[1:4], "\\midrule", lines[5], "\\bottomrule", "\\end{tabular*}")
}

coverage_report <- function(g, p, losses) {
  stopifnot(identical(g$row, 1:4608), all(g$level == (g$row - 1L) %/% 512L),
            !anyNA(g), !anyNA(p), !anyDuplicated(p[c("input","level")]),
            all(p$input %in% study_ids), all(p$level %in% 1:8))
  eligible <- g$raw > 0 & g$raw == g$projected
  base <- losses[losses$region %in% scenarios, ]
  m <- match(p$input, base$dataset)
  stopifnot(all(p$scenario == base$region[m]),
            all(p$rows == tabulate(g$level[eligible], 8L)[p$level]),
            all(p$positive == p$rows * (base$a[m] > 0 & base$b[m] > 0)),
            all(0 <= p$common_central & p$common_central <= p$common & p$common <= p$positive),
            all(p$common_central <= (p$scenario == "C4") *
                  tabulate(g$level[eligible & g$away], 8L)[p$level]))
  design <- data.frame(detail_rows = nrow(g), partial_overlap = sum(eligible),
                       C4_background = sum(eligible & g$away),
                       levels_with_partial_overlap = length(unique(g$level[eligible])) * nrow(base))
  counts <- do.call(rbind, lapply(c(scenarios, "All"), function(s) {
    q <- p[p$scenario == s | s == "All", ]
    data.frame(scenario = s, one_scale_levels = nrow(q), rows = sum(q$rows),
               both_positive = sum(q$positive), pass = sum(q$common),
               percent = 100 * sum(q$common)/sum(q$positive),
               levels_any = sum(q$common > 0),
               levels_full = sum(q$positive > 0 & q$common == q$positive),
               central = sum(q$common_central), other = sum(q$common - q$common_central))
  }))
  list(design = design, counts = counts)
}
