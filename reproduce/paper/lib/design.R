vf_methods <- c("NOC","RAW","EB0","SMASH4","PS","AP","SS","KERNEL")
vf_groups <- c("CONTEXT",vf_methods[4:8])
vf_sha <- function(p) digest::digest(file=p,algo="sha256")
vf_equal <- function(x,y,tol=1e-11) {
  stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)),max(abs(x-y),0)<=tol)
  invisible(TRUE)
}
vf_map <- function() {
  a <- list(family_order=c("O","P"),grid_n=c(128L,256L,512L),noise_sd=c(.075,.15,.30))
  m <- expand.grid(r=1:10,cell=1:9,h=1:80,KEEP.OUT.ATTRS=FALSE)
  m$family <- a$family_order[1L+(m$h-1L)%/%40L]
  m$j <- 1L+(m$h-1L)%%40L
  m$condition <- sprintf("G%02d",m$cell)
  m$n <- a$grid_n[1L+(m$cell-1L)%/%3L]
  m$sigma <- a$noise_sd[1L+(m$cell-1L)%%3L]
  m$shape_seed <- 2034000000L+m$h
  m$noise_seed <- 2034100000L+90L*(m$h-1L)+10L*(m$cell-1L)+m$r
  m$batch_id <- 1L+(m$j-1L)%/%4L
  m$id <- vapply(m$noise_seed,function(i)digest::digest(paste0("v40/",i),algo="sha256",serialize=FALSE),"")
  m <- m[order(m$batch_id,m$h,m$cell,m$r),]
  rownames(m) <- NULL
  tab <- read.delim(file.path(paper,"design.tsv"))
  observed <- unique(m[c("family","condition","n","sigma")])
  stopifnot(nrow(tab)==18L,all(tab$inputs==400),all(tab$native_groups==2400),all(tab$native_curves==3200),
    identical(lapply(observed,unname),lapply(tab[names(observed)],unname)),
    !anyDuplicated(m$id),!anyDuplicated(c(unique(m$shape_seed),m$noise_seed)),
    length(unique(m$shape_seed))==80L,all(table(m$family,m$batch_id)==360L),
    all(table(m$h,m$condition)==10L),sum(m$n)*8==17203200L,sum(m$cell==5L & m$r%%2==1L)==400L)
  m
}
vf_shape <- function(family,u) {
  stopifnot(family%in%c("O","P"),length(u)==if(family=="O")6L else 5L,all(u>=0 & u<1))
  L <- if(family=="O").48+.18*u[2] else .045+.04*u[2]
  p <- list(family=family,A=.12+.06*u[1],L=L,s=.08+(.84-L)*u[3])
  if(family=="O") c(p,list(k=4+floor(4*u[4]),phi=2*pi*u[5],psi=2*pi*u[6]))
  else c(p,list(d=.30+.40*u[4],sign=if(u[5]<.5)-1 else 1))
}
vf_mean <- function(p,x) {
  v <- (x-p$s)/p$L
  inside <- x>p$s & x<p$s+p$L
  u <- v[inside]
  f <- numeric(length(x))
  f[inside] <- if(p$family=="O") {
    4*p$A/sqrt(3*p$L)*sinpi(u)^2*(cos(2*pi*p$k*u+p$phi)+
      .5*cos(2*pi*(p$k+3)*u+p$psi))/sqrt(5/4)
  } else p$sign*p$A*sqrt(8/(3*p$L))*sinpi(ifelse(u<=p$d,u/(2*p$d),(1-u)/(2*(1-p$d))))^2
  list(f=f,inside=inside)
}
vf_mid <- function(n)(seq_len(n)-.5)/n
vf_observed <- function(id,y) {
  stopifnot(length(id)==1L,grepl("^[0-9a-f]{64}$",id),length(y)%in%c(128L,256L,512L),all(is.finite(y)))
  y <- as.numeric(y)
  list(id=id,x=vf_mid(length(y)),y=y,sigma_hat=ms_sigma(y))
}
t2_hash <- function(x) digest::digest(serialize(x,NULL,version=3L),algo="sha256",serialize=FALSE)
vf_design <- function(n) {
  stopifnot(n%in%c(128L,256L,512L))
  D <- noc_design(n)
  stopifnot(identical(D$E,rbind(diag(n),diag(n)[n:1,])),D$N==2*n,
    all(D$q<=D$qraw),all(D$qraw<=3L),all(D$q>=0L))
  D$closure <- max(abs(D$synthesis%*%D$A+D$scaling-diag(n)))
  stopifnot(D$closure<=1e-11)
  D$op <- sqrt(max(rowSums(abs(tcrossprod(D$synthesis)))))
  D
}
vf_path <- function(fit,D,name) {
  a <- fit$fits[[name]]
  z <- a$optimization
  w <- a$omega
  i <- D$active
  xi <- numeric(length(i))
  xi[i] <- expm1(a$posterior$log1[i]-a$posterior$log0[i])
  stopifnot(min(xi)>=-.75-1e-12,max(xi)<=3+1e-12)
  theta1 <- noc_evidence(fit$base,a$context$c,D,1)$theta
  nu <- (theta1-fit$base$pm)*(1+xi)
  sc <- D$n*mean(xi[i]/(1+w*xi[i]))-w
  violation <- if(w==0)max(sc,0) else if(w==1)max(-sc,0) else abs(sc)
  stopifnot(z$score["kkt"]<=1e-8,if(w>0 && w<1) diff(z$bracket)<=1e-10 else violation==0)
  vf_equal(sc,z$score["derivative"],1e-11)
  list(w=w,xi=xi,nu=nu,absolute=violation,optimizer=z)
}
vf_compact <- function(z,m,D) {
  if(m=="CONTEXT")return(list(N=vf_path(z,D,"NOC"),R=vf_path(z,D,"RAW"),
    priors=lapply(z$base$fits,function(f)f$prior),baseline=z$base$pm,
    convergence=lapply(z$base$fits,function(f)lapply(f$native,function(x)x$optreturn$converged))))
  if(m%in%c("PS","AP"))return(list(checks=z$checks,coefficients=unname(coef(z$fit)),
    corrected=z$coefficient_solution))
  if(m=="SS")return(c(z$selected,list(stationarity=z$solution$spectral_stationarity)))
  if(m=="KERNEL")return(z[c("grids","resolution_error","bandwidth")])
  list(gridmult=z$gridmult,options=z$options,valid=z$valid,levels=length(z$records),
    convergence=lapply(z$records,function(f)lapply(f$native,function(x)x$optreturn$converged)))
}
vf_fit <- function(d,D,method) {
  stopifnot(identical(names(d),c("id","x","y","sigma_hat")),identical(d,vf_observed(d$id,d$y)),
    method%in%vf_groups,D$n==length(d$y))
  warnings <- character()
  start <- proc.time()[3]
  ans <- tryCatch(withCallingHandlers({
    fit <- mc_fit(method,d,D)
    mc_validate_fit(fit,method,d,D)
    list(ok=TRUE,prediction=mc_prediction(fit,method),details=vf_compact(fit,method,D))
  },warning=function(w){
    warnings <<- c(warnings,conditionMessage(w))
    invokeRestart("muffleWarning")
  }),error=function(e)list(ok=FALSE,error=conditionMessage(e)))
  c(list(id=d$id,method=method,n=D$n,input=t2_hash(d),sigma_hat=d$sigma_hat,
         warnings=warnings,elapsed=unname(proc.time()[3]-start)),ans)
}

vf_check_group <- function(x,d,m,require_success=FALSE) {
  stopifnot(identical(x$id,d$id),identical(x$input,t2_hash(d)),identical(x$method,m),
    identical(x$n,length(d$y)),identical(x$sigma_hat,d$sigma_hat),m%in%vf_groups,
    is.logical(x$ok),length(x$ok)==1L,is.finite(x$elapsed),x$elapsed>=0)
  if(!x$ok) {
    stopifnot(!require_success,length(x$error)==1L,nzchar(x$error),is.null(x$prediction))
    return(invisible(FALSE))
  }
  p <- x$prediction
  stopifnot(identical(colnames(p),if(m=="CONTEXT")vf_methods[1:3] else m),
            nrow(p)==x$n,all(is.finite(p)),is.null(x$error))
  z <- x$details
  if(m=="CONTEXT") {
    J <- log2(2*x$n)
    H <- J*2*x$n
    stopifnot(length(z$priors)==J,length(z$baseline)==H,all(is.finite(z$baseline)),
      all(unlist(z$convergence)))
    for(pr in z$priors)if(!is.null(pr))stopifnot(all(pr$pi>=0),all(pr$sd>=0),
      length(pr$pi)==length(pr$sd),abs(sum(pr$pi)-1)<=1e-8)
    for(a in list(z$N,z$R)) {
      stopifnot(length(a$xi)==H,length(a$nu)==H,all(is.finite(c(a$xi,a$nu,a$absolute))),
        a$w>=0,a$w<=1,a$w==a$optimizer$omega,a$optimizer$score["kkt"]<=1e-8,
        a$w%in%c(0,1)||diff(a$optimizer$bracket)<=1e-10)
    }
  } else if(m%in%c("PS","AP")) {
    ck <- z$checks
    stopifnot(ck$converged,ck$outer=="full convergence",ck$method==m,ck$basis==96L,
      ck$normal_equation_residual<=1e-8,ck$gradient<=ck$native_gradient_tolerance,
      ck$REML_gate_v05$final_score_change<=ck$REML_gate_v05$score_change_limit,
      ck$edf<=96+1e-8,ck$scale>0,all(ck$sp>0),length(ck$sp)==if(m=="AP")5L else 1L,
      identical(ck$hessian_flag,ck$relative_min_hessian< -1e-8),!ck$hessian_is_acceptance_veto,
      length(z$coefficients)==96L,all(is.finite(z$coefficients)))
    if(!is.null(z$corrected))stopifnot(z$corrected$precision_certificate$valid,
      identical(as.numeric(p),as.numeric(z$corrected$prediction)))
  } else if(m=="SS")stopifnot(z$lambda>0,z$df>=2-1e-6,z$df<=x$n+1e-6,z$criterion_value>=0)
  else if(m=="KERNEL")stopifnot(z$bandwidth>0,is.finite(z$bandwidth),z$resolution_error<=1e-4)
  else stopifnot(m=="SMASH4",z$valid,all(unlist(z$convergence)),z$levels==log2(2*x$n),z$gridmult==64)
  invisible(TRUE)
}
mc_prediction<-function(z,m) {
  if(m=='CONTEXT')return(vapply(z$fits,`[[`,numeric(length(z$base$y)),'prediction'))
  if(m%in%c('PS','AP'))return(matrix(z$prediction,ncol=1,dimnames=list(NULL,m)))
  matrix(z$prediction,ncol=1,dimnames=list(NULL,m))
}
mc_fit<-function(method,d,D) {
  if(method=='CONTEXT') {
    base<-noc_base(d$y,d$sigma_hat,D);niv_check_base(base,D)
    fits<-setNames(lapply(c('NOC','RAW','EB0'),function(m) {
      z<-noc_output(base,D,m);noc_validate_output(z,base,D,m);z
    }),c('NOC','RAW','EB0'))
    return(list(base=base,fits=fits))
  }
  if(method=='SMASH4') {z<-niv_smash(d$y,d$sigma_hat);niv_check_smash(z,d$y,d$sigma_hat,D);return(z)}
  if(method%in%c('PS','AP'))return(cp_gam(d,96L,method))
  if(method=='SS')return(pc_ss_stable_fit(d,d$x,cp_cfg))
  if(method=='KERNEL')return(nr_kernel(d,nr_dpill(d)))
  stop('Unknown method')
}
mc_validate_fit<-function(z,method,d,D) {
  if(method=='CONTEXT') {
    stopifnot(identical(z$base$y,d$y),identical(z$base$sigma,d$sigma_hat))
    niv_check_base(z$base,D)
    for(m in names(z$fits))noc_validate_output(z$fits[[m]],z$base,D,m)
  } else if(method=='SMASH4')niv_check_smash(z,d$y,d$sigma_hat,D)
  else if(method%in%c('PS','AP'))mc3_validate_anchor(z,d,96L,method)
  else if(method=='SS')pc_ss_stable_validate(z,d,d$x,cp_cfg)
  else stopifnot(method=='KERNEL',z$bandwidth>0,is.finite(z$resolution_error),z$resolution_error<=1e-4,
    identical(z$grids,c(4097L,8193L)))
  p<-mc_prediction(z,method);stopifnot(nrow(p)==length(d$y),all(is.finite(p)))
  invisible(TRUE)
}
