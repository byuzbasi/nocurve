output <- dest
methods <- c("NOC", "RAW", "EB0", "SMASH4", "PS", "AP", "SS", "KERNEL")
labels <- c("NOC", "RAW", "EB0", "SMASH4", "P-spline", "Adaptive P-spline",
            "Smoothing spline", "Kernel")
colors <- c("#D62728", "#228833", "#A66A00", "#7B3294", "#00A6D6",
            "#D45087", "#233B8B", "#7A4E2D")
line_types <- c("solid", "44", "13", "4313", "2262", "3313", "122212", "51")
test_losses <- c("RMSE","MAE","MAXAE")
spectra <- read.csv(raman_file)
data_dir <- file.path(repo,"data","raman")
stopifnot(nrow(spectra)==800L, identical(spectra$channel,seq_len(800L)),
          all(diff(spectra$raman_shift)>0),all(is.finite(as.matrix(spectra))))
for(name in c("train","test")) {
  split <- read.delim(file.path(data_dir,paste0(name,".tsv")))
  stopifnot(isTRUE(all.equal(spectra[names(split)],split,tolerance=0)))
}
ref <- read.delim(file.path(data_dir,"reference_acquisitions.tsv"))
stopifnot(identical(ref$channel,spectra$channel), identical(ref$raman_shift,spectra$raman_shift),
          identical(ref$x,spectra$x), identical(names(ref)[4:19],paste0("A",1485:1500)))
Y <- as.matrix(ref[4:19])
stopifnot(identical(rowMeans(Y),spectra$reference_mean))
dispersion <- mean((Y-spectra$reference_mean)^2)
writeLines(sprintf("Within-reference mean square %.10f",dispersion), file.path(output,"dispersion.txt"))
errors <- abs(as.matrix(spectra[methods])-spectra$reference_mean)
raman_scores <- data.frame(RMSE=sqrt(colMeans(errors^2)), MAE=colMeans(errors), MAXAE=apply(errors,2L,max))
raman_table <- data.frame(Method = labels)
for (loss in test_losses) {
  value <- raman_scores[[loss]]
  number <- formatC(value, digits = 4L, format = "f", decimal.mark = ".")
  best <- value == min(value)
  number[best] <- paste0("\\textbf{", number[best], "}")
  raman_table[[loss]] <- number
}

save_table <- function(data, name, alignment, grouped = FALSE) {
  latex <- knitr::kable(data, format = "latex", booktabs = TRUE, escape = FALSE,
                       row.names = FALSE, linesep = "", align = alignment)
  if (grouped) {
    latex <- kableExtra::collapse_rows(latex, columns = 1, valign = "top", latex_hline = "major")
  } else {
    latex <- sub("^\n", "", as.character(latex))
    latex <- gsub(" +(?=\\\\\\\\)", "", latex, perl = TRUE)
  }
  writeLines(as.character(latex), file.path(output, paste0(name, ".tex")))
}

draw_legend <- function(first_label, first_color, first_width) {
  par(mar = rep(0, 4), cex = 1)
  plot.new()
  keys <- c(first_label, labels)
  settings <- list(x = "center", legend = keys, col = c(first_color, colors),
    lty = c("solid", line_types), lwd = c(first_width, rep(1.05, 8)),
    horiz = TRUE, bty = "n", cex = .78, seg.len = 1.2, x.intersp = .3,
    text.width = strwidth(keys, cex = .78))
  test <- do.call(legend, c(settings, list(plot = FALSE)))
  bounds <- par("usr")
  stopifnot(length(unique(test$text$y)) == 1L, test$rect$left >= bounds[1],
            test$rect$left + test$rect$w <= bounds[2], test$rect$top <= bounds[4],
            test$rect$top - test$rect$h >= bounds[3])
  do.call(legend, settings)
}

draw_estimates <- function(x, estimates) {
  for (j in seq_along(methods)) {
    lines(x, estimates[, j], col = colors[j], lty = line_types[j], lwd = 1.05)
  }
}

save_figure <- function(name, height, draw) {
  postscript(file.path(output, paste0(name, ".eps")), onefile = FALSE,
             horizontal = FALSE, paper = "special", width = 7, height = height,
             pointsize = 10, family = "Helvetica")
  on.exit(dev.off())
  draw()
}

save_table(raman_table, "raman_case_metrics", "lrrr")
save_figure("raman_case", 4.1, function() {
  layout(matrix(1:2, ncol = 1), heights = c(1, .15))
  par(mar = c(3.3, 3.7, .8, .7), mgp = c(2, .6, 0), tcl = -.25, cex.axis = .85, cex.lab = .9)
  estimates <- as.matrix(spectra[methods])
  plot(spectra$raman_shift, spectra$observed, type = "n", xlab = "Stored Raman coordinate",
       ylab = "Intensity", ylim = range(c(spectra$observed, estimates)))
  lines(spectra$raman_shift, spectra$observed, col = "#EBEBEB", lwd = .55)
  draw_estimates(spectra$raman_shift, estimates)
  draw_legend("Input", "#EBEBEB", .55)
})
