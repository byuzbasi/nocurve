# Function-level estimates and paired differences are already averaged over replicates.
tab <- function(k) read.delim(file.path(study,paste0(k,".tsv")),check.names=FALSE)
z <- tab("cells")
v <- tab("family_comparison")
u <- tab("local_bounds")
tune <- tab("tuning_summary")
stopifnot(nrow(z)==990, nrow(u)==36, nrow(v)==495, all(tune$records==400),
          !anyDuplicated(z[c("family","condition","term")]))
one <- function(x){stopifnot(length(x)==1L,!is.na(x));x}
fmt <- function(x,k=4L) sprintf(paste0("%.",k,"f"),one(x))
val <- function(x,se,k=4L,b=FALSE) {
 a <- fmt(x,k)
 if(b)a <- paste0("\\mathbf{",a,"}")
 paste0("$",a,"$ (",fmt(se,k),")")
}
emit <- function(name,rows,cols,merge=NULL) {
 a <- do.call(rbind,rows); stopifnot(ncol(a)==length(cols))
 text <- knitr::kable(a,format="latex",booktabs=TRUE,escape=FALSE,linesep="",
   col.names=cols,align=c("l",if(name %in% c("losses","bounds")) "l" else "r",rep("r",ncol(a)-2)))
 if(length(merge))text <- kableExtra::collapse_rows(text,columns=merge,latex_hline="major",valign="middle",longtable_clean_cut=FALSE)
 text <- sub("\\begin{tabular}", "\\begin{tabular*}{\\linewidth}",as.character(text),fixed=TRUE)
 text <- sub("{\\linewidth}{", "{\\linewidth}{@{\\extracolsep{\\fill}}",text,fixed=TRUE)
 text <- sub("\\end{tabular}", "\\end{tabular*}",text,fixed=TRUE)
 file <- file.path(dest,paste0(name,".tex"))
 stopifnot(!file.exists(file));writeLines(text,file)
}
names <- c(NOC="NOC",RAW="RAW",EB0="EB0",SMASH4="SMASH4",PS="P-spline",AP="Adaptive P-spline",SS="Smoothing spline",KERNEL="Kernel")
x <- list(); y <- list(); h <- list()
for(f in c("O","P")){
 for(m in names(names)){
  a <- subset(z,condition=="G05"&family==f)
  b <- a[a$term==paste0("MSE_NOC_minus_",m),]
  vals <- sapply(c("MSE","MAE","MAXAE"),function(k){
   r <- a[a$term==paste0(k,"_",m),]
   sc <- if(k=="MSE") 1000 else 1
   best <- min(a$estimate[a$term %in% paste0(k,"_",names(names))])
   val(r$estimate*sc,r$MCSE*sc,if(k=="MSE")3 else 5,r$estimate==best)
  })
  dd <- if(m=="NOC") "---" else val(b$estimate*1000,b$MCSE*1000,4)
  x[[length(x)+1L]] <- c(f,unname(names[m]),vals,dd)
 }
 for(g in sprintf("G%02d",1:9)){
  q <- subset(z,family==f&condition==g)
  tt <- subset(tune,family==f&condition==g)
  y[[length(y)+1L]] <- c(f,unique(q$n),fmt(unique(q$sigma),3),fmt(tt$mean[tt$term=="a"],3),fmt(tt$mean[tt$term=="b"],3),
   sapply(c("G","P","W"),function(k) val(q$estimate[q$term==k],q$MCSE[q$term==k],4)))
 }
 for(kind in c("direct","enclosed")){
  p <- subset(u,family==f&condition=="G05"&version==kind)
  h[[length(h)+1L]] <- c(f,if(kind=="direct") "Direct" else "Score bound",fmt(p$estimate,5),fmt(p$jackknife,5),fmt(p$minimum,5),fmt(p$maximum,5))
 }
}
emit("losses",x,c("Law","Method","MSE","MAE","MAXAE","NOC $-$ method"),1)
emit("conditions",y,c("Law","$n$","$\\sigma$","$\\bar a$","$\\bar b$","Saving","Cost","NOC $-$ RAW"),1:2)
labels <- c(G="Saving at $b$",P="Cost on NOC",W="NOC $-$ RAW",cost_first="Cost on RAW",context_last="Context effect at $a$",shapley_context="Mean context effect",shapley_strength="Mean strength effect")
rows <- lapply(names(labels),function(k) c(labels[k],sapply(c("O","P","D"),function(f){
 q <- if(f=="D") subset(v,condition=="G05"&term==k) else subset(z,family==f&condition=="G05"&term==k)
 val(q$estimate,q$MCSE,5)
})))
emit("components",rows,c("Contrast","Trains (O)","Peaks (P)","O $-$ P"))
emit("bounds",h,c("Law","Bound","Estimate","Jackknife SE","Minimum","Maximum"),1)

pairs <- tab("pairs")
pf <- tab("pair_functions")
stopifnot(nrow(pairs)==400, nrow(pf)==80, all(table(pairs$family,pairs$j)==5),
          !anyDuplicated(pairs[c("family","j","pair")]), !anyDuplicated(pf[c("family","j")]))
coverage <- aggregate(cbind(active,rank,partial,mixture,eligible,joint_null,single,tested,sufficient) ~ family,
                      data=pairs,FUN=sum)
write.csv(coverage,file.path(dest,"coverage.csv"),row.names=FALSE)
summary_table <- tab("pair_summary")
for(i in seq_len(nrow(summary_table))) {
  a <- summary_table[i,]
  x <- pf[pf$family==a$family,a$term]
  x <- x[is.finite(x)]
  stopifnot(length(x)==a$functions,abs(mean(x)-a$estimate)<1e-10,
            abs(sd(x)/sqrt(length(x))-a$MCSE)<1e-10)
}
write.csv(summary_table,file.path(dest,"pairs.csv"),row.names=FALSE)
