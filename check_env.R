# Run under Rscript --vanilla with R_LIBS_USER set to the project library.
args=commandArgs(TRUE)
stopifnot(length(args)==1)
lock=read.delim(args[1],colClasses="character")
stopifnot(length(.libPaths())==2,
          identical(normalizePath(.libPaths()[1]),normalizePath(Sys.getenv("R_LIBS_USER"))),
          identical(normalizePath(.libPaths()[2]),normalizePath(.Library)))
suppressPackageStartupMessages(library(InstaPrism))
stopifnot(packageVersion("InstaPrism")=="0.1.6")
local=installed.packages()
delta=lock$Version!=local[lock$Package,"Version"]
if(any(delta)) print(lock[delta,])
print(c(version=as.character(getRversion()),checked=nrow(lock),version_mismatch=sum(delta)))
stopifnot(!any(delta),getRversion()=="4.5.2")
