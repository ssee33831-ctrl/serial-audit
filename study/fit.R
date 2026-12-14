# Usage: Rscript --vanilla fit.R INPUT_DIRECTORY OUTPUT_DIRECTORY [R_LIBRARY]
# INPUT_DIRECTORY contains linear naci.tsv.gz, naci_meta.tsv, ref.tsv.gz. For a regression
# test only, also supply the archived score file naci_scores.tsv.
# The outputs contain coded participant-level data. Keep the working directory local.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3)
ip <- args[1]; op <- args[2]; dir.create(op, showWarnings=FALSE, recursive=TRUE)
if(length(args)==3L) .libPaths(c(normalizePath(args[3]),.libPaths()))
suppressPackageStartupMessages(library(InstaPrism))
stopifnot(as.character(packageVersion("InstaPrism"))=="0.1.6")
set.seed(20261213)
readmat <- function(n) as.matrix(read.delim(file.path(ip,paste0(n,".tsv.gz")),row.names=1,check.names=FALSE))
refmat <- readmat("ref")
Y <- readmat("naci")
meta <- read.delim(file.path(ip,"naci_meta.tsv"),check.names=FALSE)
archive <- file.exists(file.path(ip,"naci_scores.tsv"))
scores <- if(archive) read.delim(file.path(ip,"naci_scores.tsv"),check.names=FALSE) else meta
stopifnot(ncol(refmat)==8L, all(is.finite(refmat)),min(refmat)>=0,max(refmat)>10,
          nrow(Y)==17970L,ncol(Y)==42L,all(is.finite(Y)),min(Y)>=0,max(Y)>10,
          identical(colnames(Y),meta$id),!anyDuplicated(meta$id),
          !anyDuplicated(rownames(Y)),!anyDuplicated(rownames(refmat)),
          identical(meta,scores[,names(meta)]))
ref <- refPrepare(refmat,colnames(refmat),colnames(refmat))
target <- "tumor_squamous"
stopifnot(identical(ref@map[[target]],target))
qa <- list()
for (m in c("default","unfiltered")){
  obj <- if(m=="default") InstaPrism(bulk_Expr=Y,refPhi_cs=ref) else InstaPrism(bulk_Expr=Y,refPhi_cs=ref,filter=FALSE)
  theta <- obj@Post.ini.ct@theta
  stopifnot(identical(colnames(theta),meta$id),max(abs(colSums(theta)-1))<1e-8,min(theta)>=0)
  error <- if(archive) max(abs(theta[target,]-scores[[paste0("IP_",m)]])) else NA_real_
  if(archive) stopifnot(error<1e-9)
  phi <- obj@initial.reference@phi.cs
  Z <- InstaPrism::reconstruct_Z_ct_initial(obj,target)
  stopifnot(identical(rownames(Z),rownames(phi)),identical(colnames(Z),meta$id),
            all(is.finite(Z)),min(Z)>=0,all(rownames(Z)%in%rownames(Y)))
  if(archive) stopifnot(all(nrow(Z)==scores[[paste0("n_",m)]]))
  scores[[paste0("n_",m)]] <- nrow(Z)
  # Independent allocation identity for this single-state reference
  pr <- phi%*%obj@Post.ini.cs@theta
  rz <- Y[rownames(Z),,drop=FALSE]*(phi[,target]%o%as.numeric(obj@Post.ini.cs@theta[target,]))/pr
  err <- max(abs(rz-Z)/pmax(1,Z))
  print(c(theterr=error,Zerr=err))
  stopifnot(err<1e-6)
  mass <- colSums(Z)
  ok <- mass>1e-8 & theta[target,]>1e-8
  scores[[paste0("IP_",m)]] <- theta[target,]
  scores[[paste0("mass_",m)]] <- mass
  scores[[paste0("ok_",m)]] <- ok
  qa[[m]] <- data.frame(mode=m,n=ncol(Y),n_gene=nrow(Z),max_theta_error=error,max_z_relative_error=err,
       min_theta=min(theta[target,]),min_mass=min(mass),valid=sum(ok))
  saveRDS(obj,file.path(op,paste0("fit_",m,".rds")))
  connection <- gzfile(file.path(op,paste0("Z_",m,".tsv.gz")),"wt")
  write.table(Z,connection,quote=FALSE,col.names=NA,sep="\t")
  close(connection)
}
write.table(scores,file.path(op,"scores.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,qa),file.path(op,"FitQA.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
capture.output(sessionInfo(),file=file.path(op,"R_session.txt"))
