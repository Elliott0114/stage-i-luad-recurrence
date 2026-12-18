source("lib/cohorts.R")
# Both Boston series are held out together. Harrell concordance compares within series.
measure <- function(y,features,iter) {
  idx <- if(iter==0) seq_len(nrow(y)) else unlist(lapply(split(seq_len(nrow(y)),y$cohort),
         function(a) sample(a,length(a),replace=TRUE)),use.names=FALSE)
  a <- y[idx]
  stopifnot(all(a$stage %in% c("IA","IB")))
  answers <- list()
  for(k in unique(a$study)) {
    train <- a[study!=k]
    test <- a[study==k]
    stopifnot(!length(intersect(train$id,test$id)))
    for (j in names(features)) {
      vars <- c("stage_ib","points",features[[j]])
      form <- reformulate(c(vars,"strata(cohort)"),response="Surv(t2,r2)")
      fit <- coxph(form,data=train,ties="efron")
      b <- coef(fit)
      if(any(!is.finite(b)) || max(abs(b))>15) stop("unstable fit")
      v <- drop(as.matrix(test[,..vars]) %*% b)
      z <- rbind_all(lapply(split(seq_len(nrow(test)),test$cohort),function(ix){
        te <- test[ix]
        score <- v[ix]
        fit <- concordance(Surv(t2,r2)~score,data=te,reverse=TRUE)
        nc <- sum(fit$count[1:3])
        data.table(held_out=k,series=te$cohort[1],marker=j,n=nrow(te),events=sum(te$r2),
                train_n=nrow(train),train_ev=sum(train$r2),pairs=nc,correct=if(nc==0) 0 else fit$concordance*nc)
      }))
      answers[[paste(k,j)]] <- z
    }
  }
  z <- rbind_all(answers)
  agg <- z[,.(held_out="All",series="All",n=sum(n),events=sum(events),pairs=sum(pairs),correct=sum(correct)),by=marker]
  all <- rbind_all(list(z,agg))
  all[,C:=correct/pairs]
  all[,delta:=C-C[marker=="pathology"],by=series]
  all[,iteration:=iter]
  all
}
p <- copy(f[is.finite(mitotic)])
stopifnot(nrow(p)==222L,all(p$stage_ib==(p$stage=="IB")),uniqueN(p$study)==2L)
features <- list(pathology=NULL,replication="replication",mitoses="mitotic",joint=c("replication","mitotic"))
models <- names(features)
summarise <- function(d,iter){
  raw <- measure(d,features,iter)[series!="All"]
  out <- rbind(raw[,.(test=held_out,n,events,marker,pairs,correct)],raw[,.(test="Pooled",n,events,marker,pairs,correct)])
  out <- out[,.(n=sum(n),events=sum(events),pairs=sum(pairs),C=sum(correct)/sum(pairs)),by=.(test,marker)]
  z <- dcast(out,test+n+events+pairs~marker,value.var="C")
  z[,without_count:=replication-pathology]
  z[,with_count:=joint-mitoses]
  z[,contrast:=with_count-without_count]
  z[,rna_vs_count:=replication-mitoses]
  z[,iter:=iter]
  z
}
run <- function(d,grade){
  y <- d[,.(id,stage,stage_ib,points,study,cohort,t2,r2,replication,mitotic)]
  if(grade=="Rebuilt") y[,points:=d$points20]
  z0 <- summarise(y,0L)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(20261216)
  z <- rbindlist(parallel::mclapply(seq_len(1000L),function(i){
    failed <- function(w)data.table(iter=i,problem=conditionMessage(w))
    tryCatch(summarise(y,i)[,problem:=""],warning=failed,error=failed)
  },mc.cores=4L,mc.set.seed=TRUE),fill=TRUE)
  stopifnot(uniqueN(z$iter)==1000,nrow(z0)==3)
  z[,grade:=grade]

  r <- rbindlist(lapply(c("without_count","with_count","contrast","rna_vs_count"),function(what){
    ci <- z[problem=="" & is.finite(get(what)),.(valid=.N,lower=quantile(get(what),.025),upper=quantile(get(what),.975)),by=test]
    merge(z0[,.(test,n,events,pairs,comparison=what,estimate=get(what))],ci,by="test")
  }))
  r[,grade:=grade]
  z0[,grade:=grade]
  list(v=z0[,!"iter"],ci=r)
}
z <- lapply(c("Recorded","Rebuilt"),function(g)run(p,g))
obs <- rbindlist(lapply(z,function(k)k$v))
intervals <- rbindlist(lapply(z,function(k)k$ci))
obs[test=="TX",test:="TRACERx"]
intervals[test=="TX",test:="TRACERx"]
stopifnot(all(obs$pairs[obs$test=="Pooled"]==1907),nrow(intervals)==24)
write_tab(obs,"heldout")
write_tab(intervals,"heldout_intervals")

# Three study groups contribute to the known-substage comparison.
known <- f[stage!="I_unspecified",.(id,stage,stage_ib,points=points20,study,cohort,t2,r2,replication)]
features <- list(pathology=NULL,replication="replication")
base <- measure(known,features,0L)[series=="All"]
RNGkind("L'Ecuyer-CMRG")
set.seed(20261216)
boot <- rbind_all(parallel::mclapply(seq_len(1000L),function(i){
  tryCatch(measure(known,features,i)[series=="All",.(marker,C,delta)],
           warning=function(w)NULL,error=function(e)NULL)
},mc.cores=4L,mc.set.seed=TRUE))
ci <- boot[,.(valid=.N,lower=quantile(delta,.025),upper=quantile(delta,.975)),by=marker]
write_tab(merge(base,ci,by="marker"),"known_stage")
