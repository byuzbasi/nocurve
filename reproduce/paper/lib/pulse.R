# All 48 evaluation scans are read after the predictions have been supplied.
pred <- read.csv(pulse_file)
raw <- read_scan(3L)
keys <- c("NOC","RAW","EB0","SMASH4","PS","AP","SS","KERNEL")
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
names8 <- c("NOC","RAW","EB0","SMASH4","P-spline","Adaptive P-spline","Smoothing spline","Kernel")
makecol <- function(n,mult,digits) {
  x <- loss[[n]]*mult
  fmt <- sprintf(paste0("%.",digits,"f"),x)
  fmt[which.min(x)] <- paste0("\\textbf{", fmt[which.min(x)], "}")
  fmt
}
z <- cbind(names8, makecol("MSE",1e12,2),makecol("RMSE",1e6,3),
           makecol("MAE",1e6,3),makecol("MAXAE",1e6,2))
tab <- knitr::kable(z,format="latex",booktabs=TRUE,linesep="",escape=FALSE,
       col.names=c("Method","MSE","RMSE","MAE","MAXAE"),align="lrrrr",row.names=FALSE)
tab <- sub("\\begin{tabular}{","\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}",as.character(tab),fixed=TRUE)
tab <- sub("\\end{tabular}","\\end{tabular*}",tab,fixed=TRUE)
tablepath <- file.path(dest,"pulse.tex")
eps <- file.path(dest,"pulse.eps")
stopifnot(!file.exists(eps),!file.exists(tablepath))
key <- c("input",keys)
palette <- setNames(c("#ebebeb","#d62728","#228833","#a66a00","#7b3294","#00a6d6",
                      "#d45087","#233b8b","#7a4e2d"),key)
lty <- setNames(c("solid","solid","dashed","dotted","dotdash","2464","3514","142414","62"),key)
x <- pred$ps
postscript(file=eps,onefile=FALSE,paper="special",horizontal=FALSE,width=7,height=4.55,
           family="Helvetica",pointsize=10,colormodel="rgb",useKerning=TRUE)
par(mar=rep(0,4),mgp=c(1.9,.47,0),tcl=-.22,las=1,xaxs="i",yaxs="i",lend="round")
axes <- function(bottom,top,limits,yvals,name,showx=FALSE) {
  par(fig=c(.113,.975,bottom,top),new=showx)
  plot.new()
  plot.window(range(x),limits)
  abline(h=yvals,col="#e5eaef",lwd=.65)
  axis(2,at=yvals,cex.axis=.93,col="#768592",col.axis="#253343",lwd=.75)
  axis(1,at=seq(0,12,2),labels=showx,cex.axis=.93,col="#768592",col.axis="#253343",lwd=.75)
  box(bty="l",col="#768592",lwd=.75)
  mtext(name,2,line=3.1,las=0,cex=.96)
  if(showx)mtext("Delay (ps)",1,line=1.78,cex=.98)
}
axes(.548,.975,c(-11,36),seq(-10,30,10),"Voltage (mV)")
for(k in c("input",rev(keys))) lines(x,1000*pred[[k]],col=palette[k],lty=lty[k],
                                     lwd=if(k=="input") 3.35 else 1.02)
axes(.20,.49,c(-1.33,1.36),c(-1,0,1),"Error (mV)",TRUE)
abline(h=0,col="#9ba8b2",lwd=.7)
for(k in c("PS","NOC")){
 y <- 1000*err[[k]]
 lines(x,y,col=palette[k],lty=lty[k],lwd=1.28)
 i <- which.max(abs(y))
 points(x[i],y[i],col=palette[k],pch=16,cex=.66)
 pos <- if(k=="PS")-1 else 1
 segments(x[i]+pos*.09,y[i],x[i]+pos*.59,y[i],col=palette[k],lwd=.9)
 text(x[i]+pos*.67,y[i],if(k=="PS") "P-spline" else "NOC",
      adj=c(if(k=="PS") 1 else 0,.5),cex=.92,col="#22394b")
}
par(fig=c(0,1,0,.09),new=TRUE)
plot.new()
plot.window(c(0,504),c(0,1))
labs <- c("Input",names8)
w <- strwidth(labs,cex=.85)
gap <- (490-sum(w)-length(w)*14)/8
stopifnot(gap>1)
left <- 7+c(0,head(cumsum(w+14+gap),-1))
segments(left,.52,left+11,.52,col=palette,lty=lty,lwd=c(2.6,rep(1.12,8)))
text(left+14,.52,labs,adj=c(0,.5),cex=.85)
invisible(dev.off())
writeLines(tab,tablepath)
