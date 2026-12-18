# Reconstruct the illustrative Visium section directly from its GEO files.
source("lib/io.R")
suppressPackageStartupMessages({library(Matrix); library(UCell)})
raw_file <- function(name) file.path(inputs,paste0("GSM8427434_LM_SD_5_",name,".gz"))
genes <- fread(raw_file("features.tsv"),header=FALSE,na.strings=NULL)$V2
barcodes <- fread(raw_file("barcodes.tsv"),header=FALSE)$V1
con <- gzfile(raw_file("matrix.mtx"),"rt")
y <- as(readMM(con),"CsparseMatrix")
close(con)
stopifnot(nrow(y)==length(genes),ncol(y)==length(barcodes),!anyDuplicated(barcodes))
dimnames(y) <- list(make.unique(genes),barcodes)
y <- y[,Matrix::colSums(y>0)>250,drop=FALSE]
p <- fread(raw_file("tissue_positions_list.csv"),header=FALSE,
           col.names=c("barcode","tissue","row","col","y","x"))
a <- fread(raw_file("pathology.csv"),na.strings="")
stopifnot(!anyDuplicated(p$barcode),!anyDuplicated(a$Barcode),
          all(colnames(y) %in% p$barcode),all(colnames(y) %in% a$Barcode))
barcodes_kept <- colnames(y)
p <- p[match(barcodes_kept,barcode)]
p[,pathology:=a$Pathology[match(barcode,a$Barcode)]]
p[,region:=fcase(pathology %in% c("Cribriform","Lepidic","Micropapillary","Acinar","Solid","Papillary"),"Tumour",
                pathology %in% c("Stroma","Desmoplastic Stroma"),"Stroma",
                pathology %in% c("Lymphoid Aggregate","Lymphoid Aggregate (VI)"),"Lymphoid",default="Other")]
keep <- intersect(read_data("gene_sets")[set=="replication",gene],rownames(y))
stopifnot(all(p$tissue==1),nrow(p)==3229,sum(p$region=="Tumour")==1187,
          sum(p$region=="Stroma")==551,sum(p$region=="Lymphoid")==16,length(keep)>=40)
u <- ScoreSignatures_UCell(y,features=list(replication=keep),maxRank=1500,
          chunk.size=250,BPPARAM=BiocParallel::SerialParam(),name="_UCell")
stopifnot(identical(rownames(u),p$barcode),all(is.finite(u)))
p[,score:=as.numeric(u[,1])]
save_work(p,"section")
