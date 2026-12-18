source("lib/cohorts.R")
source("lib/primary.R")
tr <- f[is.finite(mitotic)]
tc <- fread(file.path(lo,"external_check.tsv"))
tc[,cohort:="TCGA"]
# Test the same substage or substage + STAS baselines in the original and TCGA series.
evaluate <- function(set,base,mark){
  terms <- list(base, c(base,mark),c(base,"mitotic"),c(base,"mitotic",mark))
  names(terms) <- c("base","rna","count","both")
  trials <- if(set=="Internal") c("Boston","TX") else "TCGA"
  rbind_all(lapply(trials,function(k){
    train <- if(set=="Internal") tr[study!=k] else tr
    test <- if(set=="Internal") tr[study==k] else tc
    test <- test[complete.cases(test[,..base])]
    stopifnot(!length(intersect(train$id,test$id)))
    num <- sapply(terms,function(j){
      m <- coxph(reformulate(c(j,"strata(cohort)"),"Surv(t2,r2)"),data=train,ties="efron")
      if(base[1]=="stage_ib" && length(base)==1 && set=="TCGA" && mark=="replication") {
        h <- fread(file.path(tab,"frozen.tsv"))[window=="0-2"]
        stopifnot(all(sapply(seq_along(j),function(i)any(abs(coef(m)[i]-h$beta)<1e-8))))
      }
      s <- drop(as.matrix(test[,..j])%*%coef(m))
      ct <- concordance(Surv(t2,r2)~s+strata(cohort),data=test,reverse=TRUE)$count
      if(is.matrix(ct)) ct <- colSums(ct)
      c(correct=unname(ct[1]+0.5*ct[3]),pairs=sum(ct[1:3]))
    })
    stopifnot(length(unique(num[2,]))==1)
    x <- data.table(population=set,test=k,baseline=paste(base,collapse=" + "),marker=mark,n=nrow(test),events=sum(test$r2),
                 pairs=num[2,1])
    for(j in names(terms)) x[,(j):=num[1,j]]
    x
  }))
}
together <- rbind_all(lapply(c("Internal","TCGA"),function(k){
  rbind_all(lapply(list("stage_ib",c("stage_ib","stas"),if(k=="Internal")c("stage_ib","points") else NULL),function(j){
    if(length(j)==0)return(NULL)
    rbind_all(lapply(markers,function(m)evaluate(k,j,m)))
  }))
}))
vars <- c("n","events","pairs","base","rna","count","both")
pooled <- together[population=="Internal",lapply(.SD,sum),by=.(population,baseline,marker),.SDcols=vars]
pooled[,test:="Pooled"]
ans <- rbind_all(list(together,pooled))
for (k in vars[-(1:3)]) ans[,(k):=get(k)/pairs]
ans[,delta_RNA:=rna-base]
ans[,delta_RNA_after_count:=both-count]
ans[,contrast:=delta_RNA_after_count-delta_RNA]
p <- ans[marker=="replication" & test %in% c("TCGA","Pooled")]
stopifnot(abs(p[test=="Pooled" & baseline=="stage_ib + points",both]-.670162559)<1e-7,
          abs(p[test=="TCGA" & baseline=="stage_ib",both]-.648029936)<1e-7)
write_tab(ans,"common_baselines")
