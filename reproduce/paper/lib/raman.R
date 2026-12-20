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
writeLines(sprintf("Within-reference mean square %.10f",dispersion), file.path(dest,"dispersion.txt"))
estimates <- as.matrix(spectra[app_keys])
errors <- abs(estimates-spectra$reference_mean)
loss <- data.frame(method=app_keys,MSE=colMeans(errors^2),RMSE=sqrt(colMeans(errors^2)),
                   MAE=colMeans(errors),MAXAE=apply(errors,2L,max))
application_table(file.path(dest,"raman_case_metrics.tex"),loss,1,rep(4L,4))
application_plot(file.path(dest,"raman_case.eps"),spectra$raman_shift,spectra$observed,
                 estimates,spectra$reference_mean,1,"Stored Raman coordinate","Intensity",
                 "Estimate minus reference (intensity units)",seq(200,1800,200),
                 c(200,900,1600),rep(15,8))
