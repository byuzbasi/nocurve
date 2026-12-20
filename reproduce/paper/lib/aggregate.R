vm_aggregate <- function(items,examples,tu,pf,save_tab,tmp) {
  cells <- read.delim(file.path(paper,"design.tsv"))
  all <- local_rows <- components <- regions <- influence <- list()
  by_cell <- list()
  for(i in seq_len(nrow(cells))) {
    k <- cells[i,c("family","condition","n","sigma")]
    condition <- k$condition
    keys <- paste(k$family,1:40,condition,sep="_")
    z <- items[keys]
    stopifnot(!any(vapply(z,is.null,TRUE)))
    # Match the same sampled mean across conditions, never by condition-specific key.
    stopifnot(identical(names(z),keys),length(z)==40L)
    cluster_ids <- paste(k$family,1:40,sep="_")
    names(z) <- cluster_ids
    a <- vf_cell(z,condition)
    by_cell[[paste(k$family,condition)]] <- a
    frame <- function(x) data.frame(k[rep(1,nrow(x)),],term=rownames(x),x,row.names=NULL)
    all[[i]] <- frame(a$summary)
    for(reg in c("support","outside")) {
      mm <- t(vapply(c("G","P","W"),function(nm) {
        Y <- t(vapply(z,function(o)vapply(o$details,function(v)v$contrasts[reg,nm],0.0),numeric(10)))
        vf_cluster(Y)
      },vf_cluster(a$contrasts$W)))
      regions[[length(regions)+1L]] <- data.frame(region=reg,frame(mm))
    }
    for(type in c("direct","enclosed")) {
      n_ok <- sum(!vapply(z,function(o)is.null(o[[type]]),TRUE))
      vals <- c(estimate=NA,jackknife=NA,minimum=NA,maximum=NA,radius=NA,rms_radius=NA,
                mean=NA,within=NA,pair=NA,radius2=NA,zero_root=NA,min_deleted_root=NA)
      if(n_ok==40L) {
        M <- do.call(rbind,lapply(z,"[[",type))
        stopifnot(identical(rownames(M),cluster_ids))
        w <- vf_local(M,k$n,k$sigma,type)
        vals[] <- c(w$estimate,w$jackknife,w$deletion_range,w$radius,w$rms_radius,
                    w$mean_moments,w$zero_root,min(w$min_deleted_root_inputs))
        influence[[length(influence)+1L]] <- data.frame(family=k$family,condition=condition,
          version=type,j=1:40,influence=w$influence)
      }
      local_rows[[length(local_rows)+1L]] <- data.frame(k,version=type,functions=n_ok,as.list(vals))
    }
    for(method in vf_methods) {
      bias <- vapply(z,function(x)x$bias2[method],0.0)
      variance <- vapply(z,function(x)x$variance[method],0.0)
      components[[length(components)+1L]] <- data.frame(k,method=method,
        bias2_corrected=mean(bias),bias2_MCSE=sd(bias)/sqrt(40),
        variance=mean(variance),variance_MCSE=sd(variance)/sqrt(40))
    }
  }
  panel <- do.call(rbind,all)
  save_tab(panel,"cells")
  save_tab(do.call(rbind,regions),"support")
  save_tab(do.call(rbind,local_rows),"local_bounds")
  save_tab(do.call(rbind,influence),"influence")
  save_tab(do.call(rbind,components),"bias_variance")
  dif <- grid <- list()
  for(c in unique(cells$condition)) {
    O <- by_cell[[paste("O",c)]]
    P <- by_cell[[paste("P",c)]]
    terms <- rownames(O$summary)
    diff <- t(vapply(terms,function(k)vf_independent_difference(O$summary[k,],P$summary[k,]),numeric(3)))
    dif[[c]] <- data.frame(condition=c,term=terms,diff)
    if(c!="G05")for(g in c("O","P")) {
      X <- by_cell[[paste(g,c)]]$contrasts
      base <- by_cell[[paste(g,"G05")]]$contrasts
      q <- t(vapply(terms,function(k)vf_condition_difference(X[[k]],base[[k]]),vf_cluster(X$W)))
      grid[[paste(g,c)]] <- data.frame(family=g,condition=c,reference="G05",term=terms,q)
    }
  }
  save_tab(do.call(rbind,dif),"family_comparison")
  save_tab(do.call(rbind,grid),"condition_comparison")
  vars <- setdiff(names(pf),c("family","j","eligible","structural"))
  q <- lapply(split(pf,pf$family),function(z)do.call(rbind,lapply(vars,function(k) {
    v <- z[[k]][is.finite(z[[k]])]
    data.frame(family=z$family[1],term=k,functions=length(v),
      pairs=if(k=="joint_null_loss")sum(z$structural) else if(k%in%c("same","cross","boundary","matching"))
        5*nrow(z) else sum(z$eligible),estimate=if(length(v))mean(v) else NA_real_,
      MCSE=if(length(v)>1L)sd(v)/sqrt(length(v)) else NA_real_)
  })))
  save_tab(do.call(rbind,q),"pair_summary")
  tun <- lapply(split(tu,interaction(tu$family,tu$condition,drop=TRUE)),function(z) {
    do.call(rbind,lapply(setdiff(names(z),names(rows)),function(k) {
      x <- z[[k]]
      stopifnot(all(is.finite(x)))
      data.frame(family=z$family[1],condition=z$condition[1],term=k,records=length(x),
        mean=mean(x),min=min(x),q25=unname(quantile(x,.25)),median=median(x),
        q75=unname(quantile(x,.75)),max=max(x))
    }))
  })
  save_tab(do.call(rbind,tun),"tuning_summary")
  curves <- do.call(rbind,examples)
  stopifnot(nrow(curves)==1024L,all(table(curves$family,curves$j)==256L))
  save_tab(curves,"curves")
  vm_curves(curves,file.path(tmp,"mean_curves.eps"))
  vm_effects(panel,file.path(tmp,"risk_contrasts.eps"))

}
vm_curves <- function(curves,file) {
  postscript(file,width=11,height=6.8,horizontal=FALSE,onefile=FALSE,paper="special",pointsize=11)
  on.exit(dev.off())
  layout(rbind(c(1,1),c(2,3),c(4,5)),heights=c(.36,2,2))
  par(mar=rep(0,4),family="Helvetica")
  plot.new()
  labels <- c("True mean","NOC","RAW","EB0","SMASH4","P-spline","Adaptive P-spline","Smoothing spline","Kernel")
  cols <- c("#BCC3C9","#D62728","#228833","#A66A00","#7B3294","#00A6D6","#D45087","#233B8B","#7A4E2D")
  lty <- c("solid","solid","44","13","4313","2262","3313","122212","51")
  key <- legend("center",labels,col=cols,lty=lty,lwd=c(1.5,rep(1.05,8)),horiz=TRUE,bty="n",
             cex=.88,seg.len=1.5,x.intersp=.4,text.width=strwidth(labels,cex=.88))
  stopifnot(length(unique(key$text$y))==1L,key$rect$left>=par("usr")[1],
            key$rect$left+key$rect$w<=par("usr")[2])
  par(mar=c(3.2,4,2.2,1),mgp=c(1.9,.55,0),tcl=-.25,las=1)
  for(fam in c("O","P"))for(j in 1:2) {
    a <- curves[curves$family==fam&curves$j==j,]
    mat <- as.matrix(a[c("truth",vf_methods)])
    plot(a$x,a$truth,type="l",col=cols[1],lwd=1.6,xlab="x",ylab="Response",bty="l",
      ylim=range(mat),main=sprintf("%s%02d",fam,j))
    for(i in 9:2)lines(a$x,mat[,i],col=cols[i],lty=lty[i],lwd=1.05)
  }
}
vm_effects <- function(cells,file) {
  postscript(file,width=10,height=6,horizontal=FALSE,onefile=FALSE,paper="special",pointsize=10)
  on.exit(dev.off())
  par(mfrow=c(2,3),mar=c(3.5,5,2,1),oma=c(0,0,1.8,0),mgp=c(2.1,.6,0),tcl=-.25,las=1)
  for(fam in c("O","P"))for(term in c("W","G","P")) {
    z <- cells[cells$term==term&cells$family==fam,]
    x <- seq_len(nrow(z))
    hi <- z$estimate+2*z$MCSE
    lo <- z$estimate-2*z$MCSE
    col <- rep(c("#3272AA","#228833","#A66A00"),each=3)
    plot(x,z$estimate,ylim=range(0,lo,hi),xaxt="n",type="n",bty="l",xlab="Grid size",
      ylab="",main=paste(fam,switch(term,W="NOC - RAW",G="Projection saving",P="Reselection cost")))
    axis(1,c(2,5,8),c(128,256,512))
    abline(h=0,col="#737D86",lty=2)
    segments(x,lo,x,hi,col=col,lwd=1.4)
    points(x,z$estimate,pch=19,col=col)
  }
  mtext(paste("Function means",
    "  |  1000 x MSE difference    |    Noise SD from left to right: 0.075, 0.15, 0.30    |    Bars: +/- 2 MCSE"),outer=TRUE,las=0)
}
