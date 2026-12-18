# Count matrices contain the eligible HGNC rows. Freeze scales before follow-up exclusions.
suppressPackageStartupMessages({library(edgeR);library(GSVA)})
source("lib/io.R")
sets <- make_sets()
read_matrix <- function(tag){
  x <- readRDS(file.path(inputs,paste0(tag,".rds")))
  stopifnot(is.matrix(x),all(is.finite(x)),!anyDuplicated(rownames(x)),!anyDuplicated(colnames(x)))
  x
}
score <- function(x){
  model <- ssgseaParam(x,sets,normalize=FALSE,minSize=5)
  z <- gsva(model,verbose=FALSE,BPPARAM=BiocParallel::SerialParam(progressbar=FALSE))
  cbind(data.table(id=colnames(x)),as.data.table(t(z)),MKI67=as.numeric(x["MKI67",]))
}
standardise <- function(d){
  vars <- c(names(sets),"MKI67")
  d[,(vars):=lapply(.SD,zscore),.SDcols=vars]
  d
}
regional <- read_data("regions")
coverage <- data.table(gene=sort(sets$replication))
surgical <- list()
for(k in c("BD","BV","NYU","TX","TCGA")){
  message("Scoring ",k)
  y <- read_matrix(k)
  coverage[,(k):=as.integer(gene %chin% rownames(y))]
  expr <- cpm(calcNormFactors(DGEList(counts=y),method="TMM"),log=TRUE,prior.count=2)
  if(k %in% c("BD","BV","TX")) saveRDS(expr,file.path(lo,paste0(k,"_expression.rds")),compress=FALSE)
  a <- score(expr)
  if(k=="TCGA"){
    setnames(a,"id","subject")
    save_work(a,"tcga_gene_scores")
    next
  }
  if(k=="TX"){
    stopifnot(identical(a$id,regional$region))
    a[,id:=regional$id]
    save_work(a,"regional")
    a <- a[,lapply(.SD,median),by=id]
  }
  surgical[[k]] <- standardise(a)
}
rna <- rbindlist(surgical)
stopifnot(nrow(rna)==347,!anyDuplicated(rna$id))
save_work(rna,"rna")
# Affymetrix probe sets are collapsed to one intensity per gene and sample.
arrays <- read_data("arrays")
map <- read_data("probes")
ix <- split(which(map$retained==1),map$symbol[map$retained==1])
ext <- rbind_all(lapply(unique(arrays$cohort),function(tag){
  message("Scoring ",tag)
  x <- read_matrix(tag)
  stopifnot(identical(rownames(x),map$probe))
  if(tag=="GSE31210")x <- log2(1+x)
  mat <- t(vapply(ix,function(v)if(length(v)==1)x[v,] else matrixStats::colMedians(x[v,,drop=FALSE]),numeric(ncol(x))))
  colnames(mat) <- colnames(x)
  d <- arrays[cohort==tag]
  if(tag=="GSE31210"){
    # Use the stage I–II distribution only for the reference-scale sensitivity analysis.
    stopifnot(ncol(mat)==204L,nrow(d)==162L,all(d$id %chin% colnames(mat)))
    ref <- score(mat)[,.(id,japan_reference=zscore(replication))]
    save_work(ref[match(d$id,id)],"reference_scale")
    mat <- mat[,d$id,drop=FALSE]
  }
  stopifnot(identical(colnames(mat),d$id))
  cbind(d,standardise(score(mat))[,!"id"])
}))
coverage[,GPL570:=as.integer(gene %chin% names(ix))]
coverage[,E2F:=as.integer(gene %chin% sets$E2F)]
coverage[,G2M:=as.integer(gene %chin% sets$G2M)]
write_tab(coverage,"gene_coverage")
save_work(ext,"external")
