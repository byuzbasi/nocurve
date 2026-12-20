# Render the archived comparison, or supply one directory for each of the three fresh runs.
args <- commandArgs(TRUE)
if(!length(args) %in% c(1L,4L)) stop("Usage: render.R NEW_DIR [STUDY_REPORT RAMAN_DIR PULSE_DIR]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
if(!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
source(file.path(dirname(normalizePath(script)),"lib","io.R"))
stopifnot(requireNamespace("knitr",quietly=TRUE),requireNamespace("kableExtra",quietly=TRUE))
dest <- args[1]
if(file.exists(dest)||!dir.exists(dirname(dest))) stop("Choose a new directory with an existing parent.")
verify(manifest$path)
if(length(args)==1L) {
  study <- file.path(paper,"saved")
  raman_file <- file.path(study,"raman.csv")
  pulse_file <- file.path(study,"pulse.csv")
} else {
  study <- normalizePath(args[2],mustWork=TRUE)
  raman_file <- file.path(args[3],"predictions.csv")
  pulse_file <- file.path(args[4],"predictions.csv")
}
stopifnot(file.exists(raman_file),file.exists(pulse_file),dir.create(dest))
source(file.path(paper,"lib","applications.R"))
for(section in c("families","raman","pulse")) {
  source(file.path(paper,"lib",paste0(section,".R")),local=new.env(parent=globalenv()))
}
source(file.path(paper,"lib","figures.R"),local=new.env(parent=globalenv()))
stopifnot(length(list.files(dest,pattern="[.]tex$"))==6L,
          setequal(list.files(dest,pattern="[.]eps$"),
                   c("figure_1_simulation.eps","figure_2_applications.eps")))
cat("Rendered Tables 3-8 and Figures 1-2 from saved values. No fits or draws.\n")
