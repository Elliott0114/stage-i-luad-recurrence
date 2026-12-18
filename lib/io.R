suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
options(stringsAsFactors=FALSE, mc.cores=1, warn=1)
inputs <- Sys.getenv("STUDY_INPUTS")
lo <- Sys.getenv("RUN_WORK")
tab <- Sys.getenv("RUN_TABLES")
stopifnot(dir.exists(inputs),dir.exists(lo),dir.exists(tab))
read_data <- function(name) fread(file.path(inputs,paste0(name,".tsv")),na.strings="NA")
save_work <- function(x,name) fwrite(x,file.path(lo,paste0(name,".tsv")),sep="\t",na="NA",logical01=TRUE)
write_tab <- function(x,name) {
  stopifnot(nrow(x)>0,!anyDuplicated(names(x)))
  fwrite(x,file.path(tab,paste0(name,".tsv")),sep="\t",na="NA",logical01=TRUE)
}
make_sets <- function() {
  panel <- read_data("gene_sets")
  sets <- split(panel$gene,panel$set)
  stopifnot(length(sets$replication)==65)
  sets[c("replication","E2F","G2M")]
}
cohorts <- c("BD","TX","BV","NYU")
zscore <- function(x)as.numeric(scale(x))
rbind_all <- function(x)rbindlist(x,use.names=TRUE,fill=TRUE)
med <- function(x)if(all(is.na(x)))NA_real_ else as.numeric(median(x,na.rm=TRUE))
