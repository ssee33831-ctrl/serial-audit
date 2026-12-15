# Rscript --vanilla refit_ip.R RUN_DIR
# Read only RUN_DIR/inputs. Fitted objects contain coded specimen data. Keep local.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L || (length(args)==2L && args[2]=="--omit-residual"))
expected <- if(length(args)==1L) 17970L else 17969L
op <- args[1]
ip <- file.path(op,"inputs")
stopifnot(!any(file.exists(file.path(op,c("scores.tsv","fit_default.rds","fit_unfiltered.rds","Z_default.tsv.gz","Z_unfiltered.tsv.gz")))))
if(.Platform$OS.type=="windows") Sys.setlocale("LC_ALL","English_United States.utf8")
suppressPackageStartupMessages(library(InstaPrism))
stopifnot(as.character(packageVersion("InstaPrism"))=="0.1.6")
set.seed(20261213)
readmat <- function(n) as.matrix(read.delim(file.path(ip,paste0(n,".tsv.gz")),row.names=1,check.names=FALSE))
refmat <- readmat("ref")
Y <- readmat("naci")
meta <- read.delim(file.path(ip,"naci_meta.tsv"),check.names=FALSE)
scores <- meta
stopifnot(ncol(refmat)==8L, all(is.finite(refmat)),min(refmat)>=0,max(refmat)>10,
          nrow(Y)==expected,ncol(Y)==42L,all(is.finite(Y)),min(Y)>=0,max(Y)>10,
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
  phi <- obj@initial.reference@phi.cs
  Z <- InstaPrism::reconstruct_Z_ct_initial(obj,target)
  stopifnot(identical(rownames(Z),rownames(phi)),identical(colnames(Z),meta$id),
            all(is.finite(Z)),min(Z)>=0,all(rownames(Z)%in%rownames(Y)))
  scores[[paste0("n_",m)]] <- nrow(Z)
  # Independent allocation identity for this single-state reference
  pr <- phi%*%obj@Post.ini.cs@theta
  rz <- Y[rownames(Z),,drop=FALSE]*(phi[,target]%o%as.numeric(obj@Post.ini.cs@theta[target,]))/pr
  err <- max(abs(rz-Z)/pmax(1,Z))
  stopifnot(err<1e-6)
  mass <- colSums(Z)
  ok <- mass>1e-8 & theta[target,]>1e-8
  scores[[paste0("IP_",m)]] <- theta[target,]
  scores[[paste0("mass_",m)]] <- mass
  scores[[paste0("ok_",m)]] <- ok
  qa[[m]] <- data.frame(mode=m,n=ncol(Y),n_gene=nrow(Z),max_unit_sum_error=max(abs(colSums(theta)-1)),max_z_relative_error=err,
       min_theta=min(theta[target,]),min_mass=min(mass),valid=sum(ok))
  saveRDS(obj,file.path(op,paste0("fit_",m,".rds")))
  connection <- gzfile(file.path(op,paste0("Z_",m,".tsv.gz")),"wt")
  write.table(Z,connection,quote=FALSE,col.names=NA,sep="\t")
  close(connection)
}
write.table(scores,file.path(op,"scores.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,qa),file.path(op,"FitQA.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
capture.output(sessionInfo(),file=file.path(op,"R_session.txt"))
