# Shared display order, colours and line patterns follow the simulation figure.
app_keys <- c("NOC","RAW","EB0","SMASH4","PS","AP","SS","KERNEL")
app_labels <- c("NOC","RAW","EB0","SMASH4","P-spline","Adaptive P-spline",
                "Smoothing spline","Kernel")
app_colors <- c("#D62728","#228833","#A66A00","#7B3294","#00A6D6","#D45087","#233B8B","#7A4E2D")
app_lines <- c("solid","44","13","4313","2262","3313","122212","51")

application_table <- function(path,loss,unit,digits) {
  metrics <- c("MSE","RMSE","MAE","MAXAE")
  stopifnot(!file.exists(path),identical(loss$method,app_keys),
            all(is.finite(as.matrix(loss[metrics]))),length(digits)==4L)
  body <- data.frame(Method=app_labels)
  for(i in seq_along(metrics)) {
    v <- loss[[metrics[i]]] * if(i==1L) unit^2 else unit
    shown <- formatC(v,format="f",digits=digits[i],decimal.mark=".")
    best <- v==min(v)
    shown[best] <- paste0("\\textbf{",shown[best],"}")
    body[[metrics[i]]] <- shown
  }
  hdr <- c("Method",paste0("\\makebox[.145\\linewidth][r]{",metrics,"}"))
  tab <- knitr::kable(body,format="latex",booktabs=TRUE,linesep="",escape=FALSE,
                      col.names=hdr,align="lrrrr",row.names=FALSE)
  tab <- sub("\\begin{tabular}{","\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}",
             as.character(tab),fixed=TRUE)
  writeLines(sub("\\end{tabular}","\\end{tabular*}",tab,fixed=TRUE),path)
}

application_plot <- function(path,x,input,estimate,reference,unit,xlab,ylab,errorlab,
                             xticks,mini_ticks,limits) {
  stopifnot(!file.exists(path),length(input)==length(x),length(reference)==length(x),
            identical(colnames(estimate),app_keys),nrow(estimate)==length(x),
            all(diff(x)>0),all(is.finite(c(x,input,estimate,reference))),
            length(limits)==8L,all(limits>0))
  error <- (estimate-reference)*unit
  input <- input*unit
  estimate <- estimate*unit
  # Never crop an endpoint or a large discrepancy, including in a fresh replay.
  extent <- apply(abs(error),2,max)
  limits <- pmax(limits,ifelse(extent<=limits,0,signif(1.15*extent,2)))
  xr <- extendrange(x,f=.017)
  yr <- extendrange(c(input,estimate),f=.075)
  stopifnot(xr[1]<min(x),max(x)<xr[2],min(input,estimate)>yr[1],
            max(input,estimate)<yr[2],all(extent<=limits))
  postscript(path,onefile=FALSE,paper="special",horizontal=FALSE,width=7,height=5.1,
             family="Helvetica",pointsize=10,colormodel="rgb",useKerning=TRUE)
  on.exit(dev.off())
  ink <- "#203345"
  axis_col <- "#82919E"
  input_col <- "#D4DBE0"
  par(mar=rep(0,4),mgp=c(1.6,.38,0),tcl=-.21,las=1,xaxs="i",yaxs="i",
      lend="round",col.axis=ink,col.lab=ink,fg=ink)
  panel <- function(rect,xx,yy,add=TRUE) {
    par(fig=rect,new=add)
    plot.new()
    plot.window(xx,yy)
  }
  panel(c(.102,.988,.632,.982),xr,yr,FALSE)
  yt <- pretty(yr,n=5)
  yt <- yt[yt>=yr[1] & yt<=yr[2]]
  abline(h=yt,col="#E7EBEE",lwd=.66)
  axis(2,at=yt,lwd=.75,col=axis_col,cex.axis=.94)
  axis(1,at=xticks,lwd=.75,col=axis_col,cex.axis=.94)
  box(bty="l",col=axis_col,lwd=.75)
  mtext(ylab,2,line=2.53,las=0,cex=1)
  mtext(xlab,1,line=1.48,cex=.98)
  lines(x,input,col=input_col,lwd=1.25)
  for(i in seq_along(app_keys))
    lines(x,estimate[,i],col=app_colors[i],lty=app_lines[i],lwd=1.06)

  # Lay out one row using the device's actual label widths.
  panel(c(0,1,.487,.543),c(0,504),c(0,1))
  keys <- c("Input",app_labels)
  widths <- strwidth(keys,cex=.88)
  gap <- (492-sum(widths)-length(keys)*14)/8
  left <- 6+c(0,head(cumsum(widths+14+gap),-1))
  stopifnot(gap>1,tail(left+14+widths,1)<=499)
  segments(left,.5,left+11,.5,col=c(input_col,app_colors),
           lty=c("solid",app_lines),lwd=c(2.7,rep(1.15,8)))
  text(left+14,.5,keys,adj=c(0,.5),cex=.88,col=ink)
  panel(c(0,1,.431,.482),c(0,1),c(0,1))
  text(.5,.5,errorlab,font=2,cex=.99,col=ink)
  panel(c(0,1,.001,.041),c(0,1),c(0,1))
  text(.5,.5,xlab,cex=.98,col=ink)

  for(i in seq_along(app_keys)) {
    left <- .053+.246*( (i-1)%%4 )
    base <- if(i<=4) .258 else .079
    lim <- limits[i]
    panel(c(left,left+.195,base,base+.122),xr,c(-1.12,1.12)*lim)
    abline(h=0,col="#9EABB5",lwd=.75)
    axis(2,at=c(-lim,0,lim),labels=c(-lim,0,lim),cex.axis=.82,
         col=axis_col,lwd=.65,mgp=c(1,.24,0),tcl=-.14)
    axis(1,at=mini_ticks,labels=i>4,cex.axis=.83,col=axis_col,lwd=.65,tcl=-.14)
    box(bty="l",col=axis_col,lwd=.65)
    label <- if(lim>median(limits)) paste(app_labels[i],"(wider scale)") else app_labels[i]
    mtext(label,side=3,line=.27,cex=.93,font=2,col=ink)
    # Continuous underlay keeps the samples in dash gaps visible.
    light <- rgb(t(col2rgb(app_colors[i]))*.55+255*.45,maxColorValue=255)
    lines(x,error[,i],col=light,lwd=.78)
    lines(x,error[,i],col=app_colors[i],lty=app_lines[i],lwd=.98)
    j <- which.max(abs(error[,i]))
    points(x[j],error[j,i],pch=16,col=app_colors[i],cex=.59)
  }
  invisible(NULL)
}
