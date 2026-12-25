# Validate the reported summaries against stored function and position records.
load_csv <- function(folder,file) read.csv(file.path(data,folder,paste0(file,".csv")))
same <- function(x,y) stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),
  all(abs(x-y) <= 1e-11*pmax(1,abs(y))))
methods <- c("EB0","RAW","NOC","SMASH4","PS","AP","SS","KERNEL","SG","WH")
metric <- c("MSE","RMSE","MAE","MAXAE")
loss <- load_csv("simulation","function_losses")
g <- load_csv("simulation","G05")
peak <- load_csv("simulation","peak_cells")
rnd <- load_csv("simulation","rounding")
stopifnot(nrow(loss)==7200L, nrow(g)==20L, setequal(loss$method,methods),
          !anyDuplicated(loss[c("family","condition","j","method")]),
          all(table(loss$family,loss$condition,loss$method)==40L),
          nrow(rnd)==85L,!any(as.logical(rnd$all_width)),
          nrow(unique(rnd[c("input_id","window_id")]))==26L)
for (i in seq_len(nrow(g))) {
  z <- subset(loss,condition=="G05" & method==g$method[i] & family==g$family[i])
  same(colMeans(z[metric]),unlist(g[i,metric]))
  same(sd(z$MSE)/sqrt(40),g$MSE_MCSE[i])
  t <- subset(peak,condition=="G05" & method==g$method[i] & family==g$family[i] & set=="all")
  for(k in c("absolute_height","absolute_width","absolute_position")) {
    w <- t[t$measure==k & t$metric==if(k=="absolute_width")"width" else "peak",]
    count <- if(g$family[i]=="O") 1624L else if(k=="absolute_width") 265L else 400L
    stopifnot(nrow(w)==1L,w$windows==count)
    same(w$mean_error,g[[k]][i])
  }
}
ct <- subset(load_csv("simulation","contrasts"),condition=="G05" &
             comparator=="SMASH4" & method %in% c("NOC","RAW") & measure=="MSE")
stopifnot(nrow(ct)==4L)
for(i in seq_len(nrow(ct))) {
  z <- subset(loss,condition=="G05" & family==ct$family[i])
  b <- z[z$method=="SMASH4",]
  a <- z[z$method==ct$method[i],]
  d <- a$MSE-b$MSE[match(a$j,b$j)]
  same(c(mean(d),sd(d)/sqrt(40)),c(ct$delta[i],ct$mcse[i]))
}
loc <- load_csv("raman","losses")
top <- load_csv("raman","overall")
lp <- subset(load_csv("raman","location_peaks"),comparison=="all")
ps <- subset(load_csv("raman","peak_summary"),comparison=="all")
stopifnot(nrow(loc)==6990L, all(as.logical(loc$valid)),all(loc$channels==800),
          setequal(loc$row,setdiff(0:703,c(0,88,264,440,616))),
          all(table(loc$row,loc$method)==1L),setequal(loc$method,methods))
for(i in seq_len(nrow(top))) {
  id <- top$method[i]
  same(colMeans(loc[loc$method==id,metric]),unlist(top[i,metric]))
  for(k in c("absolute_height","absolute_position","absolute_width")) {
    kind <- if(k=="absolute_width") "width" else "peak"
    x <- lp[lp$method==id & lp$metric==kind,]
    stopifnot(nrow(x)==663L,!anyDuplicated(x$row),sum(x$common)==903L)
    same(mean(x[[k]]),ps$estimate[ps$method==id & ps$metric==kind & ps$statistic==k])
  }
}
# Scan004 is excluded. Compare the stored predictions with the held-out average.
pulse <- load_csv("pulse","predictions")
read_scan <- function(i) read.table(file.path(paper,"scans",sprintf("Scan%03d.thz",i)),skip=5)
train <- read_scan(3)
same(pulse$input,train$V2)
same(pulse$ps,train$V1)
ref <- rowMeans(vapply(5:52,function(i){
  y <- read_scan(i)
  same(y$V1,train$V1)
  y$V2
},numeric(267)))
e <- load_csv("pulse","errors")
for(i in seq_len(nrow(e))) {
  d <- (pulse[[e$method[i]]]-ref)*1e6
  same(c(mean(d^2),sqrt(mean(d^2)),mean(abs(d)),max(abs(d))),unlist(e[i,-1]))
}
# Check the calibration comparison against the primary losses and the
# unchanged external predictions. Recheck ranks before any rounding.
cal <- load_csv("sensitivity","combined")
stopifnot(nrow(cal)==120L, !anyDuplicated(cal[c("study","method","loss")]))
for (source_id in c("Simulation","Raman","Terahertz")) {
  for (k in metric) {
    z <- cal[cal$study==source_id & cal$loss==k,]
    stopifnot(nrow(z)==10L, setequal(z$method,methods))
    base_loss <- switch(source_id,
      Simulation=vapply(z$method,function(m) mean(loss[[k]][loss$method==m]),numeric(1)),
      Raman=top[[k]][match(z$method,top$method)],
      Terahertz=e[[paste0(k,if(k=="MSE") "_uV2" else "_uV")]][match(z$method,e$method)])
    fixed <- !z$method %in% c("EB0","RAW","NOC")
    same(z$MAD,base_loss)
    same(z$Rice[fixed],z$MAD[fixed])
    same(z$Rice_minus_MAD_pct,100*(z$Rice-z$MAD)/z$MAD)
    same(z$rank_MAD,rank(z$MAD))
    same(z$rank_Rice,rank(z$Rice))
  }
}
