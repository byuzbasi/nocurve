smash_check <- function(sm,y,sigma,D) {
 env <- new.env(parent=globalenv())
 env$ncp_synthesis <- ncp_functions()$ncp_synthesis
 check <- ncp_rewrite(niv_check_smash,list(
   list(quote(drop(D$A %*% y)),quote(ncp_analysis(D,y))),
   list(quote(drop(D$synthesis %*% theta + D$scaling %*% y)),quote(ncp_synthesis(D,theta,y)))),env)
 check(sm,y,sigma,D)
}
D <- raman_geometry(d$y); engine <- raman_engine()
stopifnot(D$n==n,D$m==512L,D$N==1024L,D$J==10L,all(D$q<=D$qraw))
fit_one <- function(m){
 if(m=="CONTEXT"){
   b <- engine$noc_base(d$y,d$sigma_hat,D)
   engine$niv_check_base(b,D)
   members <- setNames(lapply(methods8[1:3],function(member){
     q <- engine$noc_output(b,D,member)
     engine$noc_validate_output(q,b,D,member)
     list(pred=q$prediction,w=q$omega,opt=q$optimization,
          log0=q$posterior$log0[D$active],log1=q$posterior$log1[D$active])
   }),methods8[1:3])
   return(list(Y=sapply(members, function(z)z$pred),members=members,active=sum(D$active),
               priors=lapply(b$fits,function(z)z$prior)))
 }
 if(m=="SMASH4"){
   z <- nsm_smash(d$y[D$pad_index],d$sigma_hat)
   z$prediction <- z$prediction[seq_len(n)]
   smash_check(z,d$y,d$sigma_hat,D)
   return(list(Y=z$prediction,options=z$options,levels=length(z$records)))
 }
 if(m%in%c("PS","AP")){
   z <- cp_gam(d,96L,m)
   mc3_validate_anchor(z,d,96L,m)
   return(list(Y=z$prediction,checks=z$checks,coefficients=coef(z$fit)))
 }
 if(m=="SS"){
   z <- pc_ss_stable_fit(d,d$x,cp_cfg)
   return(list(Y=z$prediction,selected=z$selected,search=z$search,stationarity=z$solution$spectral_stationarity))
 }
 stopifnot(m=="KERNEL")
 z <- n3r5_kernel(d,data.frame(candidate="native_dpill",value=NA_real_))
 return(list(Y=z$prediction[,1],bandwidth=z$table$value,resolution=z$checks$resolution_trace))
}
