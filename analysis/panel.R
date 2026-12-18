# Published continuous weights only. No survival information enters the transformations.
source("lib/io.R")
suppressPackageStartupMessages(library(DESeq2))
spec <- read_data("panel")
ccp <- spec[score=="CCP"]
oracle <- spec[score=="ORACLE"]
stopifnot(nrow(ccp)==31, nrow(oracle)==23, !anyDuplicated(spec[,.(score,gene)]),
          all(abs(ccp$weight-1/31)<1e-12),all(is.finite(oracle$weight)))
regional <- read_data("regions")
z <- rbindlist(lapply(c("BD","BV","TX"),function(k){
  expr <- readRDS(file.path(lo,paste0(k,"_expression.rds")))
  counts <- readRDS(file.path(inputs,paste0(k,".rds")))
  stopifnot(identical(dimnames(expr),dimnames(counts)),all(spec$gene %in% rownames(counts)))
  meta <- data.frame(id=colnames(counts),row.names=colnames(counts))
  dds <- DESeqDataSetFromMatrix(round(counts),meta,design=~1)
  # Adapted from Biswas et al., tracerx-oracle2, ORACLE 2 code.R.
  v <- assay(vst(dds,blind=TRUE,fitType="mean"))
  out <- data.table(id=colnames(v),CCP=colMeans(expr[ccp$gene,,drop=FALSE]),
             ORACLE=colSums(v[oracle$gene,,drop=FALSE]*oracle$weight))
  if(k=="TX"){
    stopifnot(identical(out$id,regional$region))
    out[,id:=regional$id]
    out <- out[,lapply(.SD,median),by=id]
  }
  out[,c("CCP","ORACLE"):=list(zscore(CCP),zscore(ORACLE))]
  out
}))
stopifnot(nrow(z)==224L,!anyNA(z),!anyDuplicated(z$id))
save_work(z,"panel")
