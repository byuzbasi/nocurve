# Both application tables use the same order and precision rules.
app_keys <- c("NOC","RAW","EB0","SMASH4","PS","AP","SS","KERNEL")
app_labels <- c("NOC","RAW","EB0","SMASH4","P-spline","Adaptive P-spline",
                "Smoothing spline","Kernel")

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
