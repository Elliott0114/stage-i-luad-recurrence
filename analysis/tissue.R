# Matched readouts only. No survival times imported from the assay-only collections.
source("lib/cohorts.R")
source("lib/primary.R")
suppressPackageStartupMessages(library(GSVA))
set.seed(5517)
rho <- function(x,y,nboot=2000L) {
  ok <- is.finite(x)&is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if(n<5) return(NULL)
  r <- cor(x,y,method="spearman")
  sims <- suppressWarnings(replicate(nboot,{
     i <- sample.int(n,n,replace=TRUE)
     cor(x[i],y[i],method="spearman")
  }))
  data.table(n=n,rho=r,lower=quantile(sims,.025,na.rm=TRUE),upper=quantile(sims,.975,na.rm=TRUE),
             boot_valid=sum(is.finite(sims)))
}
a <- fread(file.path(inputs,"visium_meta.tsv"))
a[,c("bulk","mitoses"):=f[match(a$id,id),.(replication,mitoses)]]
M <- fread(file.path(inputs,"visium_counts.tsv.gz"))
Y <- as.matrix(M[,-1]); rownames(Y) <- M$gene
stopifnot(identical(colnames(Y),a$profile),all(colSums(Y)==a$UMI),!anyDuplicated(rownames(Y)))
g <- intersect(make_sets()$replication,rownames(Y))
stopifnot(length(g)==63L,all(colSums(Y[g,])==a$repUMI))
mat <- log2(t(t(Y)/colSums(Y))*1e6+1)
ss <- gsva(ssgseaParam(mat,list(replication=g),normalize=FALSE,minSize=5),verbose=FALSE,
           BPPARAM=BiocParallel::SerialParam())
a[,ssGSEA:=ss[1,]]
fwrite(a,file.path(lo,"spatial_scores.tsv"),sep="\t")
sp <- rbind_all(lapply(c("All","Tumour","Stroma","Lymphoid"),function(reg){
  z <- a[region==reg]
  rbind_all(lapply(c("bulk","mitoses"),function(y) rbind_all(lapply(c("ssGSEA","per10k","UCell","mki_per10k"),function(x)
       rho(z[[x]],z[[y]])[,c("region","spatial","other"):=.(reg,x,y)]))))
}))
write_tab(sp,"spatial")
# Clinical subset correlations have 55 rather than 56 Boston validation cases.
hc <- rbind_all(lapply(cohorts,function(k){
  z <- f[cohort==k]
  rbind_all(lapply(c("mitoses","ki67","MKI67","E2F","G2M"),function(v){
     if(all(is.na(z[[v]])))return(NULL)
     rho(z$replication,z[[v]])[,c("cohort","marker"):=.(k,v)]
  }))
}))
write_tab(hc,"assay_correlations")
cp <- fread(file.path(lo,"proteomics.tsv"))
kin <- fread(file.path(lo,"kinases.tsv"))
kin <- kin[source %in% c("CDK1","CDK2")]
kin[,item:=paste(source,layer,sep="_")]
cp <- merge(cp,dcast(kin,id~item,value.var="ULM"),by="id")
stopifnot(nrow(cp)==110L,cp[stage=="I",.N]==61L)
pairs <- c("protein_replication_matched","protein_replication_ssGSEA","protein_MKI67",unique(kin$item))
ct <- rbind_all(lapply(c("all","stage_I"),function(label) {
  z <- if(label=="all") cp else cp[stage=="I"]
  rbind_all(lapply(pairs,function(y){
    x <- if(y=="protein_replication_matched") "RNA_replication_matched" else "RNA_replication_ssGSEA"
    rho(z[[x]],z[[y]])[,c("population","RNA","readout"):=.(label,x,y)]
  }))
}))
write_tab(ct,"protein")
# In each of 2,000 resamples, retain one region per patient. This estimates sampling variability only.
reg <- fread(file.path(lo,"regional.tsv"))
z <- f[cohort=="TX"]
L <- split(reg$replication,factor(reg$id,levels=z$id))
stopifnot(length(L)==75L,all(lengths(L)>0),sum(lengths(L))==156,
          max(abs(zscore(sapply(L,median))-z$replication))<1e-6)
reps <- 2000L
set.seed(1200)
draw <- vapply(L,function(x) x[sample.int(length(x),reps,replace=TRUE)],numeric(reps))
draw <- t(scale(t(draw)))
zz <- f[match(names(L),id)]
stopifnot(identical(zz$id,z$id))
# Hold the data on the other 270 patients fixed.
test <- function(i) {
  tmp <- copy(f)
  tmp[cohort=="TX",replication:=draw[i,]]
  b <- coxph(Surv(t2,r2)~replication+stage+points+strata(cohort),data=tmp)
  b1 <- coxph(Surv(t2,r2)~replication+stage+points,data=tmp[cohort=="TX"])
  c(agreement=cor(z$replication,draw[i,],method="spearman"),
    class_agreement=mean(z$rep_hi==(draw[i,]>median(draw[i,]))),
    pooled_HR=exp(unname(coef(b)[1])),TX_HR=exp(unname(coef(b1)[1])))
}
dr <- as.data.table(do.call(rbind,parallel::mclapply(seq_len(reps),test,mc.cores=4L)))
fwrite(dr,file.path(lo,"sampling.tsv"),sep="\t")
rr <- melt(dr,measure.vars=names(dr))[,.(n=.N,median=median(value),p025=quantile(value,.025),p975=quantile(value,.975)),by=variable]
write_tab(rr,"sampling")

reg[,score:=zscore(replication)]
model <- lme4::lmer(score~1+(1|id),data=reg,REML=TRUE)
vc <- as.data.table(as.data.frame(lme4::VarCorr(model)))
write_tab(data.table(patients=length(L),regions=nrow(reg),ICC=vc[grp=="id",vcov]/sum(vc$vcov)),"regional")
# Use tumour-only Visium pseudobulks downsampled to a common UMI total before ssGSEA.
suppressPackageStartupMessages(library(GSVA))
a <- fread(file.path(inputs,"visium_meta.tsv"))[region=="Tumour"]
a[,c("bulk","mitoses"):=f[match(a$id,id),.(replication,mitoses)]]
M <- fread(file.path(inputs,"visium_counts.tsv.gz"))
Y <- as.matrix(M[,a$profile,with=FALSE]); rownames(Y) <- M$gene
g <- intersect(make_sets()$replication,rownames(Y))
stopifnot(length(g)==63L, ncol(Y)==12L,all(colSums(Y)==a$UMI))
ns <- min(colSums(Y))
res <- rbind_all(lapply(1:5,function(b){
  Z <- matrix(readBin(file.path(lo,paste0("draw",b,".bin")),integer(),nrow(Y)*ncol(Y)*20L,size=4,endian="little"),nrow=nrow(Y))
  rownames(Z) <- rownames(Y)
  colnames(Z) <- paste0("P",seq_len(ncol(Z)))
  stopifnot(all(colSums(Z)==ns))
  w <- gsva(ssgseaParam(log2(1+Z),list(replication=g),normalize=FALSE,minSize=5),verbose=FALSE,
                  BPPARAM=BiocParallel::SerialParam())
  mat <- matrix(w[1,],nrow=12)
  data.table(b=b,bulk=as.numeric(cor(mat,a$bulk,method="spearman")),
             mitoses=as.numeric(cor(mat,a$mitoses,method="spearman")))
}))
write_tab(melt(res,id.vars="b")[,.(draws=.N,depth=ns,median=median(value),
            p025=quantile(value,.025),p975=quantile(value,.975)),by=variable],"spatial_depth")
