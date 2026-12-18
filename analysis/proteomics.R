source("lib/io.R")
suppressPackageStartupMessages({library(GSVA); library(decoupleR); library(org.Hs.eg.db)})
d <- read_data("cptac")
tgt <- make_sets()["replication"]
load_omics <- function(name) {
  a <- fread(file.path(inputs,paste0(name,".tsv.gz")),na.strings="NA")
  mat <- as.matrix(a[,-1])
  rownames(mat) <- a[[1]]
  stopifnot(identical(colnames(mat),d$id),!anyDuplicated(rownames(mat)))
  mat
}
omics <- list(RNA=load_omics("RNA"),protein=load_omics("protein"))
present <- function(mat,frac=1) mat[rowMeans(is.finite(mat))>=frac &
           matrixStats::rowSds(mat,na.rm=TRUE)>0,,drop=FALSE]
complete <- lapply(omics,present)
common <- Reduce(intersect,lapply(complete,rownames))
both <- lapply(tgt,intersect,y=common)
stopifnot(length(both$replication)>=20)
score <- copy(d)
for (tp in names(omics)) {
  a <- complete[[tp]]
  g <- gsva(ssgseaParam(a,tgt,normalize=FALSE,minSize=5),verbose=FALSE,
            BPPARAM=BiocParallel::SerialParam())
  stopifnot(identical(colnames(g),d$id))
  for (k in intersect(names(tgt),rownames(g))) {
    nm <- function(measure) paste(tp,k,measure,sep="_")
    set(score,j=nm("ssGSEA"),value=zscore(g[k,]))
    # Matched set means compare the same transcripts and proteins, with per-feature scaling.
    if (length(both[[k]])>=5)
      set(score,j=nm("matched"),value=zscore(rowMeans(scale(t(a[both[[k]],,drop=FALSE])))))
  }
  set(score,j=paste(tp,"MKI67",sep="_"),value=zscore(a["MKI67",]))
}
save_work(score,"proteomics")
v <- na.omit(score[,.(stage,pattern,TMT=factor(TMT),purity=TSNet,x=RNA_replication_matched,y=protein_replication_matched)])
X <- model.matrix(~stage+TMT+pattern+purity,v)
rho <- cor(lm.fit(X,rank(v$x))$residuals,lm.fit(X,rank(v$y))$residuals)
write_tab(data.table(n=nrow(v),genes=length(both$replication),partial_rho=rho),"matched_proteins")
# Link phosphosites to their parent proteins and to the curated kinase network.
ph <- present(load_omics("phospho"))
pr <- complete$protein
link <- fread(file.path(inputs,"site_map.tsv.gz"))
link <- link[site %in% rownames(ph) & parent %in% rownames(pr)]
stopifnot(!anyDuplicated(link$site))
k <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db,keytype="GOALL",columns="SYMBOL",keys="GO:0004672"))
network <- fread(file.path(inputs,"network.tsv"))
network <- merge(network[source %in% k$SYMBOL],link,by.x="target",by.y="site")
stopifnot(!anyDuplicated(network[,.(source,target)]))
m <- ph[link$site,]
y <- pr[link$parent,]
# Equal scaling per measured site. The parent-protein regression removes correlated abundance.
s <- t(scale(t(m)))
u <- t(scale(t(y)))
r <- rowSums(u*s)/(ncol(s)-1)
res <- t(scale(t(s-u*r)))
stopifnot(max(abs(rowSums(u*res)))<1e-5,all(is.finite(res)))
target_set <- tgt$replication
layers <- list(site=s,parent_adjusted=res,
               exclude_replication=res[!link$parent %chin% target_set,,drop=FALSE])
profiles <- list()
support <- list()
for (nm in names(layers)) {
  v <- layers[[nm]]
  net <- network[target %chin% rownames(v)]
  meta <- net[,.(sites=uniqueN(target),parents=uniqueN(parent)),by=source]
  meta[,used:=as.integer(sites>=5 & parents>=5)]
  net <- net[source %chin% meta[used==1,source]]
  stopifnot(all(c("CDK1","CDK2") %chin% net$source))
  support[[nm]] <- meta[source %in% c("CDK1","CDK2"),.(layer=nm,source,sites,parents)]
  fit <- as.data.table(decoupleR::run_ulm(mat=v,network=as.data.frame(net[,.(source,target,mor)]),
       .source="source",.target="target",.mor="mor",minsize=5L,center=FALSE))
  fit[,source:=as.character(source)]
  fit[,condition:=as.character(condition)]
  stopifnot(!anyDuplicated(fit[,.(source,condition)]),all(is.finite(fit$score)),
            setequal(fit$condition,d$id),nrow(fit)==nrow(d)*sum(meta$used))
  profiles[[nm]] <- fit[,.(id=condition,source,ULM=score,layer=nm)]
 }
save_work(rbind_all(profiles),"kinases")
write_tab(rbind_all(support),"kinase_support")
