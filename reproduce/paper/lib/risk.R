# Evaluate saved paths only. All vector products refer to the original grid.
vf_norm <- function(x)sqrt(sum(x*x))
vf_curve <- function(path,w,eb,D) {
  stopifnot(length(w)==1L,w>=0,w<=1)
  eb+drop(D$synthesis%*%(w*path$nu/(1+w*path$xi)))
}
vf_losses <- function(pred,f) {
  stopifnot(is.matrix(pred),nrow(pred)==length(f),all(is.finite(pred)),all(is.finite(f)))
  e <- pred-f
  rbind(MSE=colMeans(e^2),MAE=colMeans(abs(e)),MAXAE=apply(abs(e),2,max))
}
vf_native <- function(groups,d) {
  stopifnot(identical(names(groups),vf_groups))
  for(m in vf_groups)vf_check_group(groups[[m]],d,m,TRUE)
  ans <- do.call(cbind,unname(lapply(groups,"[[","prediction")))
  stopifnot(identical(colnames(ans),vf_methods))
  ans
}
# Theorem 3. The selected NOC strength and its prediction are not arguments.
vf_enclose <- function(b,xi,nu,own,raw,f,D) {
  active <- D$active
  z <- xi/(1+b*xi)
  v <- nu/(1+b*xi)^2
  s <- D$n*mean(z[active])-b
  direction <- sign(s)
  d <- if(s>0)1-b else if(s<0)b else 0
  denom <- function(y)1+direction*y*z
  K <- function(p)1+D$n*mean((z^2/p)[active])
  end <- abs(s)>=d*K(denom(d))
  l <- if(end)d else 0
  u <- if(end)d else min(d,abs(s))
  for(i in 1:2) {
    pl <- denom(l)
    pu <- denom(u)
    l <- max(l,min(d,abs(s)/K(pmin(pl,pu))))
    u <- min(u,min(d,abs(s)/K(pmax(pl,pu))))
  }
  pl <- denom(l)
  pu <- denom(u)
  stopifnot(0<=l,l<=u,u<=d,all(pl>0 & pu>0))
  shift <- function(y,p)drop(D$synthesis%*%(direction*y*v/p))
  gl <- shift(l,pl)
  gu <- shift(u,pu)
  q <- D$op*((u-l)^2/4*vf_norm(v*z/(pl*pu*pmin(pl,pu)))+
              1e-8*vf_norm(nu/pmin(1,1+xi)^2))
  e <- own-f
  cap <- (1000/D$n)*((max(vf_norm(e+gl),vf_norm(e+gu))+q)^2-sum(e^2))
  list(lo=l,hi=u,direction=direction,gl=gl,gu=gu,q=q,Pplus=cap,
       Dbar=raw-own-(gl+gu)/2,rho=vf_norm(gu-gl)/2+q)
}
vf_risk <- function(a,f,inside,D) {
  stopifnot(a$ok,a$method=="CONTEXT",length(f)==D$n,length(inside)==D$n,
    is.logical(inside),all(f[!inside]==0))
  p <- a$details
  na <- a$prediction[,"NOC"]
  rb <- a$prediction[,"RAW"]
  eb <- a$prediction[,"EB0"]
  w <- p$N$w
  b <- p$R$w
  vf_equal(na,vf_curve(p$N,w,eb,D))
  vf_equal(rb,vf_curve(p$R,b,eb,D))
  nb <- vf_curve(p$N,b,eb,D)
  ra <- vf_curve(p$R,w,eb,D)
  delta <- rb-na
  cn <- 1000/D$n
  parts <- function(i) {
    E <- function(pred)cn*sum((pred[i]-f[i])^2)
    G <- E(rb)-E(nb)
    P <- E(na)-E(nb)
    W <- E(na)-E(rb)
    reverse_cost <- E(ra)-E(rb)
    reverse_context <- E(na)-E(ra)
    size <- cn*sum(delta[i]^2)
    alignment <- 2*cn*sum((rb[i]-f[i])*delta[i])
    vf_equal(c(P-G,reverse_cost+reverse_context,size-alignment),rep(W,3),1e-10)
    c(G=G,P=P,W=W,cost_first=reverse_cost,context_last=reverse_context,
      shapley_context=(reverse_context-G)/2,shapley_strength=(P+reverse_cost)/2,
      interaction=P-reverse_cost,size=size,alignment=alignment)
  }
  z <- rbind(whole=parts(rep(TRUE,D$n)),support=parts(inside),outside=parts(!inside))
  vf_equal(z[1,],z[2,]+z[3,],1e-10)
  # Separate numerical evidence for the bound from the retained native comparison.
  envelope <- tryCatch({
    stopifnot(p$N$absolute<=1e-8)
    h <- vf_enclose(b,p$N$xi,p$N$nu,nb,rb,f,D)
    y <- min(h$hi,max(h$lo,h$direction*(w-b)))
    t <- if(h$hi>h$lo)(y-h$lo)/(h$hi-h$lo) else 0
    gap <- c(interval=abs(w-b-h$direction*y)-p$N$absolute,
             chord=vf_norm(na-nb-h$gl-t*(h$gu-h$gl))-h$q,
             radius=vf_norm(delta-h$Dbar)-h$rho,cost=z[1,"P"]-h$Pplus)
    if(any(!is.finite(gap)) || gap[1]>1e-12 || any(gap[-1]>1e-13))
      list(ok=FALSE,error="Theorem 3 enclosure",gap=gap)
    else c(list(ok=TRUE,gap=gap),h[c("lo","hi","q","rho","Pplus","Dbar")])
  },error=function(e)list(ok=FALSE,error=conditionMessage(e)))
  list(id=a$id,contrasts=z,D=delta,envelope=envelope,controls=cbind(N_b=nb,R_a=ra),
       a=w,b=b,residual=c(N=p$N$absolute,R=p$R$absolute))
}
vf_moments <- function(Z,d,h) {
  stopifnot(length(Z)==10L,ncol(d)==10L,length(h)==10L,all(h>=0),
            all(is.finite(c(Z,d,h))))
  A <- crossprod(d)
  pairs <- A[upper.tri(A)]^2
  stopifnot(length(pairs)==45L)
  c(mean=mean(Z),within=var(Z),pair=mean(pairs),radius2=mean(h^2))
}
vf_one_function <- function(P,f,risks) {
  # P is grid by method by repeat. Never pool different signals in this step.
  stopifnot(identical(dim(P),c(length(f),8L,10L)),identical(dimnames(P)[[2]],vf_methods),
    length(risks)==10L,identical(dimnames(P)[[3]],vapply(risks,"[[","","id")),
    !anyDuplicated(dimnames(P)[[3]]))
  losses <- simplify2array(lapply(1:10,function(i)vf_losses(P[,,i],f)))
  curves <- apply(P,c(1,2),mean)
  variance <- colMeans(apply(P,c(1,2),var))
  bias <- colMeans((curves-f)^2)-variance/10
  vf_equal(rowMeans(losses["MSE",,]),bias+variance)
  breakdown <- vapply(risks,function(r)r$contrasts["whole",],risks[[1]]$contrasts["whole",])
  vf_equal(breakdown["W",],1000*(losses["MSE","NOC",]-losses["MSE","RAW",]),1e-10)
  direct <- vf_moments(breakdown["W",],do.call(cbind,lapply(risks,"[[","D")),numeric(10))
  E <- lapply(risks,"[[","envelope")
  enclosed <- if(all(vapply(E,"[[",TRUE,"ok")))vf_moments(
    vapply(E,"[[",0.0,"Pplus")-breakdown["G",],do.call(cbind,lapply(E,"[[","Dbar")),
    vapply(E,"[[",0.0,"rho")) else NULL
  paired <- -sweep(losses[,-1,,drop=FALSE],c(1,3),losses[,1,],"-")
  list(losses=losses,paired=paired,curves=curves,bias2=bias,variance=variance,
       direct=direct,enclosed=enclosed,breakdown=breakdown)
}
vf_tuning <- function(groups,d,f,inside,sigma) {
  pred <- vf_native(groups,d)
  z <- groups$CONTEXT$details
  c(noise_ratio=d$sigma_hat/sigma,a=z$N$w,b=z$R$w,a_below_b=z$N$w<z$R$w,
    N0=z$N$w==0,N1=z$N$w==1,R0=z$R$w==0,R1=z$R$w==1,
    N_EB0=all(pred[,"NOC"]==pred[,"EB0"]),R_EB0=all(pred[,"RAW"]==pred[,"EB0"]),
    PS_df=groups$PS$details$checks$edf,AP_df=groups$AP$details$checks$edf,
    PS_flag=groups$PS$details$checks$hessian_flag,AP_flag=groups$AP$details$checks$hessian_flag,
    SS_df=groups$SS$details$df,SS_boundary=groups$SS$details$boundary,
    bandwidth=groups$KERNEL$details$bandwidth,grid_energy=mean(f^2),occupancy=sum(inside))
}
vf_cluster <- function(y,main_native=FALSE) {
  stopifnot(identical(dim(y),c(40L,10L)),all(is.finite(y)))
  m <- rowMeans(y)
  mcse <- sd(m)/sqrt(40)
  within <- mean(apply(y,1,var))/10
  c(estimate=mean(m),MCSE=mcse,within=within,between=var(m)-within,
    sign=if(abs(mean(m))<=2*mcse)0 else sign(mean(m)),precision=if(main_native)mcse>.010 else NA)
}
vf_condition_difference <- function(y,reference) {
  stopifnot(!is.null(rownames(y)),!anyDuplicated(rownames(y)),
    !anyDuplicated(rownames(reference)),setequal(rownames(y),rownames(reference)))
  vf_cluster(y-reference[rownames(y),,drop=FALSE])
}
vf_independent_difference <- function(o,p) {
  d <- unname(o["estimate"]-p["estimate"])
  se <- sqrt(unname(o["MCSE"]^2+p["MCSE"]^2))
  c(estimate=d,MCSE=se,sign=if(abs(d)<=2*se)0 else sign(d))
}
vf_cell <- function(items,condition) {
  stopifnot(length(items)==40L,!is.null(names(items)),!anyDuplicated(names(items)),
    condition%in%sprintf("G%02d",1:9))
  row_matrix <- function(fn) t(vapply(items,fn,numeric(10L)))
  terms <- rownames(items[[1]]$breakdown)
  data <- setNames(lapply(terms,function(k)row_matrix(function(a)a$breakdown[k,])),terms)
  measures <- rownames(items[[1]]$losses)
  for(metric in measures)for(method in vf_methods) {
    data[[paste(metric,method,sep="_")]] <- row_matrix(function(a)a$losses[metric,method,])
    if(method!="NOC")data[[paste(metric,"NOC_minus",method,sep="_")]] <-
      row_matrix(function(a)a$paired[metric,method,])
  }
  results <- t(vapply(names(data),function(k)vf_cluster(data[[k]],condition=="G05" && k=="W"),
    vf_cluster(data$W)))
  rownames(results) <- names(data)
  vf_equal(results["W",1:2],1000*results["MSE_NOC_minus_RAW",1:2],1e-10)
  list(contrasts=data,summary=results,
    oscillation_pattern=results["G","sign"]==1 && results["W","sign"]== -1,
    reversal_pattern=results["G","sign"]==1 && results["P","sign"]==1 && results["W","sign"]==1)
}
vf_local <- function(m,n,sigma,version) {
  stopifnot(version%in%c("direct","enclosed"),nrow(m)==40L,!anyDuplicated(rownames(m)),
            identical(colnames(m),c("mean","within","pair","radius2")),all(is.finite(m)),
            all(m[,-1]>=0),if(version=="direct")all(m[,4]==0) else TRUE)
  radius <- .2*sigma
  value <- function(z) {
    u <- colMeans(z)
    unname(u[1]+sqrt(expm1(.04)*u[2])+2*1000/n*radius*exp(.02)*(u[3]^.25+sqrt(u[4])))
  }
  deletes <- vapply(1:40,function(i)value(m[-i,,drop=FALSE]),0.0)
  args <- if(version=="direct")2:3 else 2:4
  minima <- apply(vapply(1:40,function(i)colMeans(m[-i,args,drop=FALSE]),numeric(length(args))),1,min)
  list(estimate=value(m),jackknife=sqrt(39/40*sum((deletes-mean(deletes))^2)),
       influence=setNames(39*(value(m)-deletes),rownames(m)),deletion_range=range(deletes),
       mean_moments=colMeans(m),min_deleted_root_inputs=minima,zero_root=any(minima==0),
       radius=radius,rms_radius=radius/sqrt(n))
}
