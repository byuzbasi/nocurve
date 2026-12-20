write_tsv <- function(a,path) {
  stopifnot(!file.exists(path))
  write.table(a,path,sep="\t",row.names=FALSE,quote=TRUE,na="NA")
}
make_inputs <- function() {
  tmp <- tempfile("inputs-",tmpdir=out)
  stopifnot(dir.create(tmp))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  shapes <- split(seq_len(nrow(rows)),rows$h)
  pars <- lapply(shapes,function(ii) {
    a <- rows[ii[1],]
    stopifnot(length(unique(rows$shape_seed[ii]))==1L)
    set.seed(a$shape_seed)
    vf_shape(a$family,runif(if(a$family=="O")6L else 5L))
  })
  keys <- paste(rows$h,rows$n,sep="_")
  truth <- setNames(lapply(which(!duplicated(keys)),function(i)
    vf_mean(pars[[as.character(rows$h[i])]],vf_mid(rows$n[i]))),unique(keys))
  data <- setNames(lapply(seq_len(nrow(rows)),function(i) {
    set.seed(rows$noise_seed[i])
    vf_observed(rows$id[i],truth[[keys[i]]]$f+rows$sigma[i]*rnorm(rows$n[i]))
  }),rows$id)
  stopifnot(length(pars)==80L,length(truth)==240L,length(data)==7200L)
  saveRDS(data,file.path(tmp,"observed.rds"),version=3)
  saveRDS(list(pars=pars,truth=truth),file.path(tmp,"reference.rds"),version=3)
  write_tsv(rows,file.path(tmp,"design.tsv"))
  seal(tmp)
  stopifnot(!file.exists(pool),file.rename(tmp,pool))
}
