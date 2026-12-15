# Rscript --vanilla compare_fits.R REFERENCE_RUN REPEAT_RUN EMPTY_OUTPUT
# Both runs include inputs/, scores, fitted S4 objects and exported Z matrices.
# Use only trusted local RDS objects. Keep the specimen-level report private.
args=commandArgs(TRUE)
stopifnot(length(args)==3, !dir.exists(args[3]))
suppressPackageStartupMessages(library(InstaPrism))
stopifnot(packageVersion("InstaPrism")=="0.1.6")
dir.create(args[3],recursive=TRUE)
d=args[1:2]
readpair=function(file) lapply(d,function(v) read.delim(file.path(v,file),check.names=FALSE))
matrixpair=function(file) lapply(d,function(v) as.matrix(read.delim(file.path(v,file),row.names=1,check.names=FALSE)))
rr=list(); per=list()
score=readpair("scores.tsv")
keys=c("id","case","time","non_pCR")
stopifnot(identical(score[[1]][keys],score[[2]][keys]),!anyDuplicated(score[[1]]$id),nrow(score[[1]])==42)
mode="input"
check=function(item,l,tol=1e-8){
 a=l[[1]]; b=l[[2]]
 if(is.matrix(a) && !identical(rownames(a),rownames(b))){
   stopifnot(!anyDuplicated(rownames(a)),!anyDuplicated(rownames(b)),setequal(rownames(a),rownames(b)))
   b=b[rownames(a),,drop=FALSE]
 }
 stopifnot(identical(dim(a),dim(b)),identical(dimnames(a),dimnames(b)),length(a)==length(b),all(is.finite(a)),all(is.finite(b)))
 err=abs(a-b)
 scaled=err/pmax(1,abs(a))
 rr[[length(rr)+1]]<<-data.frame(mode=mode,item=item,entries=length(a),exact=sum(err==0),max_abs=max(err),max_scaled=max(scaled),tolerance=tol,failed=sum(scaled>tol))
 if(is.matrix(a)&&identical(colnames(a),score[[1]]$id)){
 per[[length(per)+1]]<<-data.frame(mode=mode,item=item,visit=colnames(a),exact=colSums(err==0),max_abs=apply(err,2,max),max_scaled=apply(scaled,2,max))
 }
}
cpm=function(a) log2(1+sweep(a,2,1e6/colSums(a),"*"))
for(i in c("ref","naci","recon")){
 mat=matrixpair(paste0("inputs/",i,".tsv.gz"))
 check(i,mat)
 if(i=="recon") check("recon_log2",lapply(mat,cpm))
}
check("analytical_score",lapply(score,"[[","project"),1e-9)
for(mode in c("default","unfiltered")){
 x=lapply(d,function(v)readRDS(file.path(v,paste0("fit_",mode,".rds"))))
 stopifnot(identical(x[[1]]@map,x[[2]]@map))
 check("theta_cell_type",lapply(x,function(a)a@Post.ini.ct@theta),1e-9)
 check("theta_cell_state",lapply(x,function(a)a@Post.ini.cs@theta),1e-9)
 check("phi",lapply(x,function(a)a@initial.reference@phi.cs))
 check("scaler",lapply(x,function(a)a@initial.scaler))
 z=matrixpair(paste0("Z_",mode,".tsv.gz"))
 check("Z_export",z)
 check("log2_CPM",lapply(z,cpm))
 for(cell in names(x[[1]]@map)){
  zz=lapply(x,function(a) InstaPrism::reconstruct_Z_ct_initial(a,cell))
  check(paste0("Z_",cell),zz)
  if(cell=="tumor_squamous") for(i in 1:2) stopifnot(max(abs(zz[[i]]-z[[i]])/pmax(1,z[[i]]))<1e-10)
 }
 for(i in c("IP_","mass_","n_","ok_"))check(i,lapply(score,"[[",paste0(i,mode)),if(i%in%c("n_","ok_"))0 else 1e-9)
 for(th in c(.1,.15,.2,.25,.3)){
  check(sprintf("pass_%.2f",th),lapply(score,function(a) a[[paste0("IP_",mode)]]>=th),0)
 }
}
out=do.call(rbind,rr)
write.table(out,file.path(args[3],"agreement.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,per),file.path(args[3],"specimens_PRIVATE.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(out[out$failed>0,])
print(aggregate(cbind(max_abs,max_scaled)~mode,out,max))
stopifnot(all(out$failed==0))
