library(knitr);library(kableExtra)
sim <- file.path(data,"simulation")
ram <- file.path(data,"raman")
read <- function(path,nm) read.csv(file.path(path,paste0(nm,".csv")),stringsAsFactors=FALSE)
ids <- c("EB0","RAW","NOC","SMASH4","PS","AP","SS","KERNEL","SG","WH")
names0 <- c("EB0","RAW","NOC","SMASH4","P-spline","Adaptive P-spline","Smoothing spline","Kernel","SG","WH")
fmt <- function(x,k) {
  v <- sprintf(paste0("%.",k,"f"),x)
  ifelse(x==min(x),paste0("\\textbf{",v,"}"),v)
}
tab <- function(df,labels,name,collapse=FALSE) {
  f <- file.path(dest,paste0(name,".tex"))
  stopifnot(!file.exists(f),!anyNA(df))
  q <- kable(df,"latex",booktabs=TRUE,escape=FALSE,linesep="",row.names=FALSE,col.names=labels,
             align=c(rep("l",1+collapse),rep("r",ncol(df)-1-collapse)))
  if(collapse) q <- collapse_rows(q,columns=1,latex_hline="none",valign="middle")
  z <- strsplit(as.character(q),"\n",fixed=TRUE)[[1]]
  z <- z[nzchar(trimws(z))]
  z[1] <- sub("tabular}{","tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}",z[1],fixed=TRUE)
  z <- sub("end{tabular}","end{tabular*}",z,fixed=TRUE)
  if(collapse) z <- append(z,"\\midrule",which(grepl(" & WH &",z,fixed=TRUE))[1])
  writeLines(z,f)
}
a <- read(sim,"G05")
g <- do.call(rbind,lapply(c("O","P"), function(law) {
  x <- a[a$family==law,]; x <- x[match(ids,x$method),]
  stopifnot(all(x$method==ids),all(is.finite(x$absolute_width)))
  data.frame(law,names0,mse=paste(fmt(1000*x$MSE,3),sprintf("(%.3f)",1000*x$MSE_MCSE)),
             rmse=fmt(x$RMSE,5),mae=fmt(x$MAE,5),maxae=fmt(x$MAXAE,5),
             h=fmt(x$absolute_height,4),p=fmt(x$absolute_position,3),w=fmt(x$absolute_width,3),
             usable=x$widths)
}))
tab(g,c("Law","Method","MSE","RMSE","MAE","MAXAE","Height","Pos.","Width","Valid"),"simulation",TRUE)
y <- read(ram,"overall");z <- read(ram,"peak_summary")
stopifnot(identical(y$method,ids),all(y$available==699))
peak <- function(k) {
 u <- subset(z,comparison=="all" & metric!="window" & statistic==paste0("absolute_",k))
 stopifnot(all(u$windows==903),all(u$locations==663));fmt(u$estimate[match(ids,u$method)],4)
}
tab(data.frame(names0,mse=fmt(y$MSE,5),rmse=fmt(y$RMSE,6),mae=fmt(y$MAE,5),mx=fmt(y$MAXAE,4),
 h=peak("height"),p=peak("position"),w=peak("width"),miss=round(1081*(1-y$peak_resolved_pct/100))),
 c("Method","MSE","RMSE","MAE","MAXAE","Height","Pos.","Width","Miss"),"raman")
x <- read(file.path(data,"pulse"),"errors")
stopifnot(nrow(x)==10L,setequal(x$method,ids))
x <- x[match(ids,x$method),]
stopifnot(all(vapply(x[-1],function(col) ids[which.min(col)]=="SG",logical(1))))
tab(data.frame(names0,fmt(x$MSE_uV2,2),fmt(x$RMSE_uV,3),fmt(x$MAE_uV,3),fmt(x$MAXAE_uV,2)),
 c("Method","MSE","RMSE","MAE","MAXAE"),"pulse")
all0 <- read(file.path(data,"sensitivity"),"combined")
studies <- c(Simulation=7200,Raman=699,Terahertz=1)
metrics <- c("MSE","RMSE","MAE","MAXAE")
stopifnot(nrow(all0)==120L,all(all0$inputs==studies[all0$study]),
  all(abs(all0$Rice_minus_MAD_pct-100*(all0$Rice/all0$MAD-1))<1e-8),
  all(with(subset(all0,!method %in% ids[1:3]), MAD==Rice)))
results <- do.call(rbind,lapply(names(studies),function(key){
  a0 <- subset(all0,study==key)
  mt <- lapply(metrics,function(y){
    r <- subset(a0,loss==y)
    stopifnot(nrow(r)==10,setequal(r$method,ids),
      all(r$rank_MAD==rank(r$MAD)),all(r$rank_Rice==rank(r$Rice)))
    r[match(ids,r$method),]
  })
  if(key=="Terahertz")for(i in 1:4)stopifnot(isTRUE(all.equal(mt[[i]]$MAD,x[[i+1]],tolerance=1e-12)))
  r <- mt[[1]][1:3,]
  fs <- function(z)switch(key,Simulation=sprintf("%.5f",z*1000),Raman=sprintf("%.5f",z),Terahertz=sprintf("%.2f",z))
  change <- function(i)sprintf("$%+.2f$",mt[[i]]$Rice_minus_MAD_pct[1:3])
  data.frame(key,r$method,fs(r$MAD),fs(r$Rice),change(1),change(2),change(3),change(4),
             sprintf("$%d\\to%d$",r$rank_MAD,r$rank_Rice),check.names=FALSE)
}))
lab <- c("Study","Method","MAD","Rice","MSE","RMSE","MAE","MAXAE","Rank")
q <- kable(results,"latex",booktabs=TRUE,escape=FALSE,linesep="",row.names=FALSE,col.names=lab,align=c("l","l",rep("r",7)))
q <- collapse_rows(q,columns=1,latex_hline="none",valign="middle")
q <- add_header_above(q,c(" "=2,"Mean MSE"=2,"Percentage change"=4,"MSE"=1),escape=FALSE)
lines0 <- strsplit(as.character(q),"\n",fixed=TRUE)[[1]]
lines0 <- lines0[nzchar(trimws(lines0))]
lines0[1] <- sub("tabular}{","tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}",lines0[1],fixed=TRUE)
lines0 <- sub("end{tabular}","end{tabular*}",lines0,fixed=TRUE)
for(i in rev(which(grepl(" & NOC &",lines0,fixed=TRUE))[1:2])) lines0 <- append(lines0,"\\midrule",i)
writeLines(lines0,file.path(dest,"calibration.tex"))
