# All 48 evaluation scans are read after the predictions have been supplied.
pred <- read.csv(pulse_file)
raw <- read_scan(3L)
keys <- app_keys
stopifnot(identical(pred$j,seq_len(267L)), all(is.finite(as.matrix(pred))),
          max(abs(pred$ps-raw$ps))<1e-13, max(abs(pred$input-raw$volts))<1e-15)
Y <- vapply(5:52,function(i) {
 z <- read_scan(i)
 stopifnot(identical(z$ps,raw$ps))
 z$volts
},numeric(267))
ref <- rowMeans(Y)
err <- as.data.frame(as.matrix(pred[keys])-ref)
loss <- data.frame(method=keys,MSE=colMeans(err^2),RMSE=sqrt(colMeans(err^2)),
                   MAE=colMeans(abs(err)),MAXAE=sapply(err,function(x)max(abs(x))))
write.csv(loss,file.path(dest,"pulse_errors.csv"),row.names=FALSE)
write.csv(data.frame(ps=raw$ps,reference=ref,err),file.path(dest,"pulse_deviations.csv"),row.names=FALSE)
halves <- cbind(rowMeans(Y[,1:24]),rowMeans(Y[,25:48]))
diagnostics <- list(half_peak_ps=raw$ps[apply(halves,2,which.max)],
                    half_difference_V=sqrt(mean((halves[,1]-halves[,2])^2)),
                    unprocessed_MSE=mean((raw$volts-ref)^2),
                    NOC_peak_V=max(pred$NOC),reference_peak_V=max(ref),
                    NOC_worst_error_share=max(err$NOC^2)/sum(err$NOC^2))
dput(diagnostics,file=file.path(dest,"pulse_checks.txt"))
application_table(file.path(dest,"pulse.tex"),loss,1e6,c(2L,3L,3L,2L))
application_plot(file.path(dest,"pulse.eps"),pred$ps,pred$input,as.matrix(pred[keys]),
                 ref,1000,"Delay (ps)","Voltage (mV)","Estimate minus reference (mV)",
                 seq(0,12,2),c(0,6,12),c(rep(1.4,7),6))
