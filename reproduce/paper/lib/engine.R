pins <- jsonlite::fromJSON(file.path(repo, "dependency_pins.json"))
for (i in seq_len(nrow(pins))) {
  name <- pins$name[i]
  if (!requireNamespace(name, quietly = TRUE) ||
      as.character(packageVersion(name)) != pins$version[i]) {
    stop("Install the pinned dependency ", name, " ", pins$version[i])
  }
}
stopifnot(requireNamespace("nocurve", quietly = TRUE))
python <- Sys.which("python3")
if (!nzchar(python)) stop("Python 3 is required for the numerical certificate and simulation summaries")
source(file.path(repo, "lib/methods.R"), local = TRUE)
for (name in c("ms_sigma", "noc_design", "noc_base", "noc_output", "noc_validate_output",
               "noc_assert", "niv_check_base", "niv_check_native", "niv_pm", "n3a_impulse",
               "n3a_level", "ncp_descriptor", "ncp_functions", "ncp_rewrite", "ncp_analysis",
               "noc_inverse", "noc_details", "noc_wd", "noc_posterior_cpp", "noc_evidence")) {
  assign(name, getFromNamespace(name, "nocurve"))
}

# The spline's numerical controls are identical for the two study parts.
cp_cfg <- list(ss = list(low = -1.5, high = 1.5, tol = 1e-4, eps = 2e-8, maxit = 500L),
               ss_prediction_tol = 1e-8, ss_boundary_tol = 1e-3,
               ss_stable = list(probe_spar = 0.5, search_points = 129L, matrix_tol = 1e-10))
nr_raw <- function(...) invisible(NULL)
ap4_certificate <- function(sys, c, z) {
  input <- jsonlite::toJSON(ap4_payload(sys, c, z), auto_unbox = TRUE)
  text <- system2(python, c("-B", shQuote(file.path(root, "lib/certify_ap_residual_v04.py"))),
                  input = input, stdout = TRUE, stderr = TRUE)
  status <- attr(text, "status")
  stopifnot(is.null(status) || status == 0L)
  cert <- jsonlite::fromJSON(paste(text, collapse = "\n"))
  stopifnot(cert$valid, cert$normal_pass_exact, cert$readout_pass_exact,
            cert$normal_equation_residual_upper <= 1e-8, cert$tolerance == 1e-8,
            !cert$optimization_executed)
  cert
}
# Enlarge only the dimension guards in temporary build copies.
root <- tempfile("precision-")
cache <- file.path(root,"lib")
stopifnot(dir.create(cache,recursive=TRUE),Sys.getenv("PYTHONOPTIMIZE","0")=="0")
extend_limit <- function(file,old,new) {
  x <- readLines(file.path(repo,"lib",file))
  stopifnot(sum(grepl(old,x,fixed=TRUE))==1L)
  writeLines(sub(old,new,x,fixed=TRUE),file.path(cache,file))
}
extend_limit("certify_ap_residual_v04.py","n<=256","n<=512")
extend_limit("ap_strong_penalty_v04.cpp","n>256","n>512")
Rcpp::sourceCpp(file.path(cache,"ap_strong_penalty_v04.cpp"),cacheDir=cache)
cp_gam_check <- function(f,d,k,method) mc3_check(f,d,k,method,allow_solve=TRUE)
mc3_policy$version <- "native-REML-prospective"
mc3_policy$new_REML_fits <- mc3_policy$new_noise_draws <- NULL
raman_geometry <- function(y) {
  impulse <- n3a_impulse(length(y))
  levels <- lapply(0:(impulse$J - 1L), function(j) n3a_level(y, impulse, j))
  design <- ncp_descriptor(y, impulse, levels)
  noc_assert(design$analysis, noc_details(noc_wd(y[design$index])))
  design
}
raman_engine <- function() {
  f <- ncp_functions()
  f$noc_base <- ncp_rewrite(f$noc_base,
    list(list(quote(c(y, rev(y))), quote(y[D$index]))), f)
  f$noc_inverse <- ncp_rewrite(noc_inverse,
    list(list(quote(N <- 2L * n), quote(N <- length(theta) %/% w$nlevels))), f)
  f
}
