# Only the main grid. Compute input-independent coordinates once per geometry.
vf_coordinates <- function(D) {
  stopifnot(D$n==256L)
  idx <- which(D$active & D$qraw>0L & D$qraw==D$q)
  E <- D$A[idx,,drop=FALSE]/sqrt(D$aa[idx])
  PE <- t(vapply(seq_along(idx),function(j) {
    Q <- D$Qraw[[idx[j]]]
    drop(Q%*%crossprod(Q,E[j,]))
  },numeric(D$n)))
  kap <- rowSums(PE^2)
  ok <- kap>0 & kap<1
  e <- E[ok,,drop=FALSE]
  k <- kap[ok]
  # Normalize the actual residual as in v36. The analytic denominator loses
  # precision when the raw span almost contains the target.
  r <- PE[ok,,drop=FALSE]
  r <- r-rowSums(r*e)*e
  h <- r/sqrt(rowSums(r^2))
  i <- idx[ok]
  vf_equal(rowSums(e*h),numeric(length(i)),1e-8)
  vf_equal(rowSums(h^2),rep(1,length(i)),1e-8)
  v <- lapply(seq_along(i),function(j) {
    Q <- D$Q[[i[j]]]
    r <- drop(crossprod(Q,h[j,]))
    vf_equal(drop(Q%*%r),h[j,],1e-8)
    r
  })
  list(nrank=length(idx),i=i,k=k,e=e,h=h,v=v,level=1L+(i-1L)%/%D$N)
}
vf_conditional <- function(odd,even,f,inside,sigma,D,g) {
  stopifnot(D$n==256L,odd$ok,odd$method=="CONTEXT",odd$id!=even$id,
    length(f)==D$n,length(inside)==D$n,all(f[!inside]==0),sigma>0)
  b <- odd$details$R$w
  p <- odd$details$priors
  usable <- vapply(p,function(a)!is.null(a) && sum(a$pi[a$sd==0])>0 &&
                     sum(a$pi[a$sd>0])>0 && sum(a$pi[a$sd==0])<1,TRUE)
  j <- which(usable[g$level])
  ids <- g$i[j]
  counts <- c(active=sum(D$active),rank=g$nrank,partial=length(g$i),mixture=length(j),
    eligible=if(b>0)length(j) else 0L)
  if(!length(j) || b==0)return(list(available=FALSE,counts=counts))
  null <- vapply(ids,function(i)all(D$A[i,inside]==0) && all(D$B[[i]][,inside,drop=FALSE]==0),TRUE)
  target <- g$e[j,,drop=FALSE]
  orth <- g$h[j,,drop=FALSE]
  X <- drop(target%*%even$y)/sigma
  Z <- drop(orth%*%even$y)/sigma
  beta <- drop(target%*%f)/sigma
  eta <- drop(orth%*%f)/sigma
  vf_equal(c(beta[null],eta[null]),numeric(2*sum(null)),1e-8)
  eta[null] <- beta[null] <- 0
  K <- g$k[j]
  W <- vapply(j,function(a) {
    k <- g$i[a]
    if(D$q[k]==1L)return(0)
    U <- drop(crossprod(D$Q[[k]],even$y))/sigma
    v <- g$v[[a]]
    sum((U-v*sum(v*U))^2)
  },0.0)
  energies <- function(raw) vapply(ids,function(i)
    sum(crossprod(if(raw)D$Qraw[[i]] else D$Q[[i]],even$y)^2)/sigma^2,0.0)
  vf_equal(energies(TRUE),W+(sqrt(K)*X+sqrt(1-K)*Z)^2,1e-8)
  vf_equal(energies(FALSE),W+Z^2,1e-8)
  q <- D$q[ids]
  se <- sigma*sqrt(D$aa[ids])
  by_level <- split(seq_along(ids),g$level[j])
  pass <- rep(NA,length(ids))
  single <- logical(length(ids))
  for(ii in by_level) {
    a <- p[[g$level[j[ii[1]]]]]
    slab <- a$sd[a$sd>0 & a$pi>0]
    if(length(slab)!=1L)next
    single[ii] <- TRUE
    t <- ii[q[ii]%in%2:3]
    if(length(t))pass[t] <- passes_bound(b,sum(a$pi[a$sd==0]),slab^2/(slab^2+se[t]^2),
      W[t],q[t],K[t],abs(eta[t]),null[t])
  }
  counts <- c(counts,joint_null=sum(null),single=sum(single),unsupported_rank=sum(single & !q%in%2:3),
              tested=sum(!is.na(pass)),sufficient=sum(pass,na.rm=TRUE))
  eval_loss <- function(x,z,mu) {
    T1 <- W+(sqrt(K)*x+sqrt(1-K)*z)^2
    T2 <- W+z^2
    A <- B <- numeric(length(x))
    underflow <- 0L
    for(ii in by_level) {
      a <- p[[g$level[j[ii[1]]]]]
      calc <- function(T) {
        y <- noc_posterior_cpp(x[ii]*se[ii],se[ii]^2,a$pi,a$sd,2*pchisq(T[ii],q[ii])-1,b)
        list(factor=as.numeric(y$factor),zeros=sum(y$posterior_prob[,a$pi>0,drop=FALSE]==0))
      }
      raw <- calc(T1)
      noc <- calc(T2)
      A[ii] <- raw$factor
      B[ii] <- noc$factor
      underflow <- underflow+raw$zeros+noc$zeros
    }
    diff <- x*(A-B)*(x*(A+B)-2*mu)
    vf_equal(diff,(x*A-mu)^2-(x*B-mu)^2,1e-10)
    c(loss=mean(diff),null_loss=if(any(null))mean(diff[null]) else NA_real_,
      equal_factors=sum(A==B),cdf_ties=sum(pchisq(T1,q)==pchisq(T2,q)),
      zero_posterior=underflow)
  }
  actual <- eval_loss(X,Z,beta)
  grid <- rbind(c(0,0),cbind(c(-2,2,-4,4,-8,8),0),cbind(0,c(-2,2,-4,4,-8,8)))
  shifts <- t(apply(grid,1,function(u)eval_loss(X-beta+u[1],Z-eta+u[2],u[1])))
  groups <- c("origin",rep(c("beta2","beta4","beta8","eta2","eta4","eta8"),each=2))
  means <- tapply(shifts[,"loss"],groups,mean)
  list(available=TRUE,counts=counts,actual=actual,axes=means,raw_axes=cbind(grid,shifts),
       level_counts=table(g$level[j]),row_hash=t2_hash(ids))
}
vf_integral <- function(path,eb,f,b,D) {
  off <- (1:19)/sqrt(4*(1:19)^2-1)
  J <- matrix(0,20,20)
  J[cbind(1:19,2:20)] <- off
  E <- eigen(J+t(J),symmetric=TRUE)
  t <- (E$values+1)/2
  w <- b[2]+diff(rev(b))*t
  weight <- E$vectors[1,]^2
  vf_equal(c(sum(weight),sum(weight*t)),c(1,.5))
  den <- 1+outer(path$xi,w)
  value <- D$synthesis%*%(path$nu*rep(w,each=length(path$nu))/den)
  residual <- f-eb-value
  deriv <- path$nu/den^2
  L <- vapply(seq_len(D$J),function(k) {
    idx <- (k-1L)*D$N+seq_len(D$N)
    G <- D$synthesis[,idx,drop=FALSE]%*%deriv[idx,,drop=FALSE]
    drop((residual*G)%*%weight)
  },numeric(D$n))
  vf_equal((b[1]-b[2])*rowSums(L)*2,(f-vf_curve(path,b[2],eb,D))^2-
             (f-vf_curve(path,b[1],eb,D))^2,1e-10)
  colSums(L)
}
vf_exchange <- function(odd,even,f,D) {
  stopifnot(D$n==256L,odd$ok,even$ok,odd$id!=even$id,odd$method=="CONTEXT",even$method=="CONTEXT")
  items <- list(odd,even)
  b <- vapply(items,function(x)x$details$R$w,0.0)
  gamma <- D$n/sum(D$active)
  rhs <- function(a) {
    h <- a$details$R$xi
    q <- vapply(b,function(w)gamma*colSums(matrix(h/(1+w*h),D$N,D$J)),numeric(D$J))
    list(q=q,curv=gamma*sum(h^2/((1+b[1]*h)*(1+b[2]*h))))
  }
  r <- lapply(items,rhs)
  K <- 1+(r[[1]]$curv+r[[2]]$curv)/2
  xi <- rowMeans(r[[1]]$q-r[[2]]$q)/K
  boundary <- (sum(r[[2]]$q[,2])-b[2]-sum(r[[1]]$q[,1])+b[1])/K
  vf_equal(sum(xi)+boundary,b[1]-b[2])
  c0 <- 1000/D$n
  fit <- lapply(1:2,function(i) {
    a <- items[[i]]
    eb <- a$prediction[,"EB0"]
    path <- a$details$N
    own <- vf_curve(path,b[i],eb,D)
    exchanged <- vf_curve(path,b[3L-i],eb,D)
    list(L=vf_integral(path,eb,f,b,D),change=c0*sum((f-exchanged)^2-(f-own)^2),exchange=exchanged)
  })
  ell <- fit[[1]]$L-fit[[2]]$L
  map <- c0*outer(xi,ell)
  gains <- c(same=sum(diag(map)),cross=sum(map[row(map)!=col(map)]),
             boundary=c0*boundary*sum(ell))
  total <- (fit[[1]]$change+fit[[2]]$change)/2
  vf_equal(sum(gains),total,1e-10)
  list(contributions=c(gains,matching=total),closure=abs(sum(gains)-total),
       map=map,exchanged=cbind(fit[[1]]$exchange,fit[[2]]$exchange))
}

# API for one matched function. Verify IDs before accessing prior, coordinates or truth.
vf_pair_ids <- function(m) {
  stopifnot(nrow(m)==10L,all(m$condition=="G05"),all(m$n==256L),all(m$sigma==.15),
    length(unique(m$h))==1L,length(unique(m$shape_seed))==1L,!anyDuplicated(m$noise_seed),
    setequal(m$r,1:10),!anyDuplicated(m$id))
  matrix(m$id[order(m$r)],ncol=2L,byrow=TRUE,dimnames=list(NULL,c("odd","even")))
}
vf_one_pair <- function(ids,records,inputs,truth,D,g) {
  stopifnot(identical(names(ids),c("odd","even")),length(unique(ids))==2L)
  for(id in ids)vf_check_group(records[[id]],inputs[[id]],"CONTEXT",TRUE)
  o <- records[[ids[1]]]
  e <- records[[ids[2]]]
  list(ids=ids,conditional=vf_conditional(o,inputs[[ids[2]]],truth$f,truth$inside,.15,D,g),
    exchange=vf_exchange(o,e,truth$f,D))
}
vf_five_pairs <- function(pairs,ids) {
  stopifnot(length(pairs)==5L,identical(dim(ids),c(5L,2L)),!anyDuplicated(c(ids)))
  for(i in 1:5)stopifnot(identical(pairs[[i]]$ids,ids[i,]))
  z <- lapply(pairs,"[[","conditional")
  eligible <- Filter(function(x)x$available,z)
  joint <- Filter(function(x)x$counts["joint_null"]>0,eligible)
  losses <- function(items,key)if(length(items))mean(vapply(items,function(x)x$actual[key],0.0)) else NA_real_
  axes <- if(length(eligible))colMeans(do.call(rbind,lapply(eligible,"[[","axes"))) else NULL
  list(pairs=5L,eligible=length(eligible),structural=length(joint),
    loss=losses(eligible,"loss"),joint_null_loss=losses(joint,"null_loss"),axes=axes,
    stage_counts=lapply(z,"[[","counts"),exchange=colMeans(do.call(rbind,lapply(pairs,
      function(a)a$exchange$contributions))))
}
