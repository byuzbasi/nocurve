vm_dims <- function() list(functions=80L,inputs=7200L,groups=43200L,curves=57600L,controls=14400L,pairs=400L,exchanged=800L,values=17203200L)
vm_check_report <- function(dest) {
  a <- jsonlite::fromJSON(file.path(dest,"summary.json"))
  dims <- vm_dims()
  stopifnot(a$runtime==ctx$signature,a$fixture==small,a$failed==0,
    all(vapply(names(dims),function(k)a[[k]]==dims[[k]],TRUE)))
  tab <- function(k)read.delim(file.path(dest,paste0(k,".tsv")),stringsAsFactors=FALSE)
  m <- tab("losses")
  tuning <- tab("tuning")
  contrasts <- tab("risk")
  matched <- tab("pairs")
  cell <- tab("cells")
  cost <- tab("costs")
  enclosure <- tab("envelopes")
  stopifnot(identical(paste(cost$id,cost$method,sep="_"),map$task_id),
    nrow(cost)==dims$groups,all(is.finite(cost$seconds)),sum(cost$warnings)==a$warnings,
    identical(enclosure$id,rows$id),sum(enclosure$accepted)==a$bounds_passed,
    nrow(tab("condition_comparison"))==16L*55L,nrow(tab("support"))==108L,
    nrow(tab("bias_variance"))==144L,all(is.finite(matched$matching)),
    !anyDuplicated(matched[c("family","j","pair")]))
  if(!small) {
    ok <- tab("local_bounds")
    ok <- ok[ok$version=="enclosed",]
    for(i in seq_len(nrow(ok))) {
      idx <- rows$family==ok$family[i]&rows$condition==ok$condition[i]
      stopifnot(sum(idx)==400L,all(enclosure$accepted[idx])==is.finite(ok$estimate[i]))
    }
  }
  stopifnot(identical(m$id,rep(rows$id,each=8L)),identical(m$method,rep(vf_methods,nrow(rows))),
    all(is.finite(as.matrix(m[c("MSE","MAE","MAXAE")]))),all(m$MAE>=0),all(m$MAXAE>=m$MAE),
    identical(tuning$id,rows$id),all(tuning$a>=0&tuning$a<=1&tuning$b>=0&tuning$b<=1),
    identical(contrasts$id,rep(rows$id,each=3L)),all(is.finite(contrasts$W)),
    nrow(matched)==dims$pairs,all(matched$closure<=1e-10),
    identical(matched$odd,rows$id[rows$condition=="G05"&rows$r%%2L==1L]),
    identical(matched$even,rows$id[rows$condition=="G05"&rows$r%%2L==0L]),
    nrow(cell)==18L*55L,!anyDuplicated(cell[c("family","condition","term")]),
    all(is.finite(cell$estimate)),all(is.finite(cell$MCSE)),all(cell$MCSE>=0),
    nrow(tab("family_comparison"))==9L*55L,nrow(tab("local_bounds"))==36L,
    nrow(tab("curves"))==1024L,nrow(tab("pair_functions"))==if(small)1L else 80L)
  vf_equal(contrasts$P-contrasts$G,contrasts$W,1e-10)
  vf_equal(contrasts$W[contrasts$region=="whole"],1000*(m$MSE[m$method=="NOC"]-m$MSE[m$method=="RAW"]),1e-10)
  if(!small) {
    stopifnot(all(table(m$family,m$condition,m$method)==400))
    for(k in which(cell$term=="W")) {
      u <- contrasts[contrasts$region=="whole" & contrasts$family==cell$family[k] &
        contrasts$condition==cell$condition[k],]
      q <- tapply(u$W,u$j,mean)
      stopifnot(length(q)==40L)
      vf_equal(c(cell$estimate[k],cell$MCSE[k]),c(mean(q),sd(q)/sqrt(40)),1e-10)
    }
  }
  for(p in c("mean_curves.eps","risk_contrasts.eps")) {
    f <- file.path(dest,p)
    stopifnot(file.size(f)>1000,grepl("EPSF",readLines(f,n=1)))
  }
  invisible(TRUE)
}
vm_report <- function() {
  dest <- file.path(out,"report")
  if(dir.exists(dest))return(vm_check_report(dest))
  tmp <- tempfile("building-",tmpdir=out)
  stopifnot(dir.create(tmp))
  reference <- readRDS(file.path(pool,"reference.rds"))
  g <- vf_coordinates(geos[["256"]])
  N <- nrow(rows)
  tuning <- losses <- costs <- risks <- envelopes <- vector("list",N)
  items <- diagnostics <- pair_rows <- examples <- list()
  warnings <- bounds <- values <- controls <- exchanges <- 0L
  for(b in 1:10) {
    emit("evaluating_sealed_predictions",batch=b)
    idx <- which(rows$batch_id==b)
    rec <- read_part(b)
    stopifnot(identical(names(rec),map$task_id[map$id%in%rows$id[idx]]))
    for(ii in split(idx,factor(paste(rows$h[idx],rows$condition[idx]),levels=unique(paste(rows$h[idx],rows$condition[idx]))))) {
      u <- rows[ii,]
      key <- paste(u$family[1],u$j[1],u$condition[1],sep="_")
      n <- u$n[1]
      D <- geos[[as.character(n)]]
      truth <- reference$truth[[paste(u$h[1],n,sep="_")]]
      f <- truth$f
      stopifnot(length(f)==n,identical(truth,vf_mean(reference$pars[[as.character(u$h[1])]],vf_mid(n))))
      A <- array(NA_real_,c(n,8L,nrow(u)),dimnames=list(NULL,vf_methods,u$id))
      L <- vector("list",nrow(u))
      for(k in seq_along(ii)) {
        i <- ii[k]
        id <- rows$id[i]
        d <- ctx$data[[id]]
        G <- setNames(rec[paste(id,vf_groups,sep="_")],vf_groups)
        pred <- vf_native(G,d)
        A[,,k] <- pred
        values <- values+length(pred)
        loss <- vf_losses(pred,f)
        meta <- rows[i,c("family","j","condition","n","sigma","r","id"),drop=FALSE]
        losses[[i]] <- data.frame(meta[rep(1L,8L),],method=vf_methods,t(loss),row.names=NULL)
        tu <- vf_tuning(G,d,f,truth$inside,rows$sigma[i])
        stopifnot(all(is.finite(tu)))
        tuning[[i]] <- data.frame(meta,as.list(tu),sigma_hat=d$sigma_hat,
          PS_residual=G$PS$details$checks$normal_equation_residual,
          AP_residual=G$AP$details$checks$normal_equation_residual,
          SS_lambda=G$SS$details$lambda,kernel_error=G$KERNEL$details$resolution_error)
        nw <- vapply(G,function(a)length(a$warnings),1L)
        warnings <- warnings+sum(nw)
        costs[[i]] <- data.frame(id=id,method=vf_groups,seconds=vapply(G,"[[",0.0,"seconds"),
                                warnings=nw,row.names=NULL)
        z <- vf_risk(G$CONTEXT,f,truth$inside,D)
        L[[k]] <- z
        controls <- controls+ncol(z$controls)
        E <- z$envelope
        bounds <- bounds+as.integer(E$ok)
        field <- function(k)if(E$ok)E[[k]] else NA_real_
        envelopes[[i]] <- data.frame(id=id,accepted=E$ok,error=if(E$ok)"" else E$error,
          abs_N=z$residual[1],abs_R=z$residual[2],lo=field("lo"),hi=field("hi"),Pplus=field("Pplus"),rho=field("rho"))
        risks[[i]] <- data.frame(meta[rep(1L,3L),],region=rownames(z$contrasts),z$contrasts,row.names=NULL)
      }
      if(nrow(u)!=10L) {
        stopifnot(small,u$condition[1]!="G05")
        next
      }
      stopifnot(identical(u$r,1:10))
      H <- vf_one_function(A,f,L)
      if(u$condition[1]=="G05") {
        ids <- vf_pair_ids(u)
        C <- setNames(rec[paste(u$id,"CONTEXT",sep="_")],u$id)
        pairs <- lapply(1:5,function(j)vf_one_pair(ids[j,],C,ctx$data,truth,D,g))
        avg <- vf_five_pairs(pairs,ids)
        diagnostics[[key]] <- data.frame(family=u$family[1],j=u$j[1],
          eligible=avg$eligible,structural=avg$structural,loss=avg$loss,joint_null_loss=avg$joint_null_loss,
          as.list(avg$exchange),as.list(if(is.null(avg$axes))setNames(rep(NA_real_,7),
            c("beta2","beta4","beta8","eta2","eta4","eta8","origin")) else avg$axes))
        for(j in 1:5) {
          a <- pairs[[j]]
          z <- a$conditional
          counts <- setNames(integer(10L),c("active","rank","partial","mixture","eligible","joint_null",
                                             "single","unsupported_rank","tested","sufficient"))
          stopifnot(all(names(z$counts)%in%names(counts)))
          counts[names(z$counts)] <- z$counts
          if(z$available)stopifnot(nrow(z$raw_axes)==13L,all(is.finite(z$axes)))
          anomalies <- function(v)if(z$available)z$actual[v]+sum(z$raw_axes[,v]) else 0
          pair_rows[[length(pair_rows)+1L]] <- data.frame(family=u$family[1],j=u$j[1],pair=j,
            odd=ids[j,1],even=ids[j,2],as.list(counts),as.list(a$exchange$contributions),
            closure=a$exchange$closure,equal_factors=anomalies("equal_factors"),
            cdf_ties=anomalies("cdf_ties"),zero_posterior=anomalies("zero_posterior"),row.names=NULL)
          exchanges <- exchanges+ncol(a$exchange$exchanged)
        }
        if(u$j[1]<=2L)examples[[key]] <- data.frame(family=u$family[1],j=u$j[1],x=vf_mid(n),truth=f,H$curves)
        H$pairs <- pairs
      }
      H$details <- L
      items[[key]] <- H
    }
    rec <- NULL
    invisible(gc())
  }
  emit("function_level_summary")
  # Detailed controls, corrections and signed row diagnostics are retained without per-fit files.
  saveRDS(items,file.path(tmp,"function_evidence.rds"),version=3)
  totals <- list(functions=length(reference$pars),inputs=N,groups=nrow(map),curves=N*8L,
    controls=controls,pairs=length(pair_rows),exchanged=exchanges,values=values)
  stopifnot(all(unlist(totals)==unlist(vm_dims())))
  save_tab <- function(x,k)write_tsv(x,file.path(tmp,paste0(k,".tsv")))
  for(k in c("tuning","losses","risks","costs","envelopes","diagnostics","pair_rows"))
    save_tab(do.call(rbind,get(k)),switch(k,risks="risk",diagnostics="pair_functions",pair_rows="pairs",k))
  vm_aggregate(items,examples,do.call(rbind,tuning),do.call(rbind,diagnostics),save_tab,tmp)
  jsonlite::write_json(c(totals,list(fixture=small,failed=0,warnings=warnings,bounds_checked=N,
    bounds_passed=bounds,runtime=ctx$signature,study_draws=if(small)0L else 7280L,
    note=if(small)"Engineering only. Cell and figure checks use repeated algebraic inputs." else
      "Independent functions. Conditional effects use eligible pairs only.")),
    file.path(tmp,"summary.json"),auto_unbox=TRUE,pretty=TRUE)
  vm_check_report(tmp)
  stopifnot(!dir.exists(dest),file.rename(tmp,dest))
}
