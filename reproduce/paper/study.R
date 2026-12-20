# Sequential reference implementation. Only "generate" uses a random-number generator.
args <- commandArgs(TRUE)
if(!length(args) || !args[1] %in% c("check","generate","fit","evaluate") ||
   length(args)!=if(args[1]=="check")1L else 2L)
  stop("Usage: study.R check | generate DIRECTORY | fit DIRECTORY | evaluate DIRECTORY")
mode <- args[1]
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
if(!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
source(file.path(dirname(normalizePath(script)),"lib","io.R"))
for(k in c("design","inputs","risk","pairs","aggregate","evaluate"))
  source(file.path(paper,"lib",paste0(k,".R")))
verify("paper/design.tsv")
small <- FALSE
rows <- vf_map()
map <- rows[rep(seq_len(nrow(rows)),each=6L),c("id","n","batch_id")]
map$method <- rep(vf_groups,nrow(rows))
map$task_id <- paste(map$id,map$method,sep="_")
rownames(map) <- NULL
stopifnot(nrow(map)==43200L, nrow(rows)==7200L, !anyDuplicated(map$task_id),
          identical(unique(map$batch_id),1:10),all(table(map$batch_id)==4320L))
if(mode=="check") {
  verify(manifest$path)
  cat("Verified design and archived inputs. 80 functions, 7200 observation vectors, 43200 groups. No fits or draws.\n")
  quit(save="no")
}
out <- args[2]
if(mode=="generate") {
  if(file.exists(out) || !dir.exists(dirname(out))) stop("Choose a new directory with an existing parent.")
  stopifnot(dir.create(out))
}
out <- normalizePath(out,mustWork=TRUE)
pool <- file.path(out,"inputs")
parts <- file.path(out,"native")
invisible(compiler::enableJIT(0L))
threads <- c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
             "NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS")
stopifnot(all(Sys.getenv(threads)=="1"), compiler::enableJIT(-1L)==0L)
source(file.path(paper,"lib","engine.R"))
source(file.path(repo,"lib","diagnostic_replay.R"))
code <- c(script,list.files(file.path(paper,"lib"),full.names=TRUE),
          list.files(file.path(repo,"lib"),full.names=TRUE), file.path(repo,"dependency_pins.json"),
          file.path(paper,"design.tsv"),list.files(file.path(dirname(repo),"R"),full.names=TRUE),
          list.files(file.path(dirname(repo),"src"),pattern="[.](cpp|h)$",full.names=TRUE))
signature <- t2_hash(list(R=R.version.string,platform=R.version$platform,
                           package=as.character(packageVersion("nocurve")),rows=rows,
                           code=unname(vapply(code,sha,""))))
seal <- function(dir) {
  files <- list.files(dir,full.names=TRUE)
  z <- data.frame(name=basename(files),size=file.size(files),sha256=unname(vapply(files,sha,"")),
                  signature=signature)
  write_tsv(z,file.path(dir,"manifest.tsv"))
}
check_seal <- function(dir,required) {
  m <- read.delim(file.path(dir,"manifest.tsv"))
  stopifnot(!anyDuplicated(m$name), setequal(m$name,required),all(m$signature==signature))
  for(i in seq_len(nrow(m))){
    path <- file.path(dir,m$name[i])
    stopifnot(file.size(path)==m$size[i],sha(path)==m$sha256[i])
  }
}
if(mode=="generate") {
  make_inputs()
  stopifnot(dir.create(parts))
}
check_seal(pool,c("design.tsv","observed.rds","reference.rds"))
if(mode=="generate") quit(save="no")
ctx <- list(signature=signature,data=readRDS(file.path(pool,"observed.rds")))
stopifnot(identical(names(ctx$data),rows$id))
batch_path <- function(i) file.path(parts,sprintf("part_%02d",i))
read_part <- function(b) {
  dir <- batch_path(b)
  check_seal(dir,"fits.rds")
  a <- readRDS(file.path(dir,"fits.rds"))
  tasks <- map[map$batch_id==b,]
  stopifnot(identical(names(a),tasks$task_id))
  for(i in seq_along(a))
    vf_check_group(a[[i]],ctx$data[[tasks$id[i]]],tasks$method[i],TRUE)
  a
}
emit <- function(phase,...) message(phase," ",paste(...,collapse=" "))
if(mode=="evaluate" && dir.exists(file.path(out,"report"))) {
  for(b in 1:10) invisible(read_part(b))
  vm_check_report(file.path(out,"report"))
  quit(save="no")
}
if(mode=="evaluate") stopifnot(all(dir.exists(batch_path(1:10))))
geos <- setNames(lapply(c(128L,256L,512L),vf_design),c("128","256","512"))
if(mode=="fit") {
  for(b in 1:10) {
    target <- batch_path(b)
    if(!dir.exists(target)) {
      tasks <- map[map$batch_id==b,]
      fits <- setNames(vector("list",nrow(tasks)),tasks$task_id)
      for(i in seq_len(nrow(tasks))) {
        d <- ctx$data[[tasks$id[i]]]
        obj <- vf_fit(d,geos[[as.character(tasks$n[i])]],tasks$method[i])
        if(!obj$ok) stop(tasks$task_id[i],": ",obj$error)
        vf_check_group(obj,d,tasks$method[i],TRUE)
        obj$seconds <- obj$elapsed
        fits[[i]] <- obj
        if(i%%60==0L) message("Batch ",b,"/10  ",i,"/",nrow(tasks))
      }
      tmp <- tempfile("building-",tmpdir=parts)
      stopifnot(dir.create(tmp))
      saveRDS(fits,file.path(tmp,"fits.rds"),version=3,compress=FALSE)
      seal(tmp)
      check_seal(tmp,"fits.rds")
      stopifnot(identical(fits,readRDS(file.path(tmp,"fits.rds"))),!file.exists(target),
                file.rename(tmp,target))
      rm(fits)
    }
    invisible(read_part(b))
    message("Verified ",4320L*b,"/43200 saved groups")
  }
} else {
  for(b in 1:10) check_seal(batch_path(b),"fits.rds")
  vm_report()
}
