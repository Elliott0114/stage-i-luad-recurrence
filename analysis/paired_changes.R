source("lib/cohorts.R")
p <- copy(f[is.finite(mitotic)])
p[,reconstructed:=interaction(cohort,stage,hg20,stas,vpi,lvi,drop=TRUE)]
ord <- split(seq_len(nrow(p)),p$cohort)
fit <- function(a,grade_label) {
  a[,profile:=if(grade_label=="Recorded")exactstratum else reconstructed]
  b <- function(fm){
    model <- coxph(fm,data=a,ties="efron")
    beta <- coef(model)
    if(any(!is.finite(beta))||max(abs(beta))>15)stop("Unstable coefficient")
    beta
  }
  before <- c(b(Surv(t2,r2)~replication+strata(profile)),b(Surv(t2,r2)~mitotic+strata(profile)))
  after <- b(Surv(t2,r2)~replication+mitotic+strata(profile))
  stopifnot(identical(names(before),names(after)))
  after-before
}
one <- function(i) {
  ii <- if(!i) seq_len(nrow(p)) else unlist(lapply(ord,function(x)sample(x,length(x),replace=TRUE)),use.names=FALSE)
  rbindlist(lapply(c("Recorded","Rebuilt"),function(g){
    failed <- function(w)data.table(iter=i,grade=g,issue=conditionMessage(w))
    tryCatch({
      d <- fit(p[ii],g)
      data.table(iter=i,grade=g,issue="",rna=d[1],count=d[2],difference=d[1]-d[2])
    },error=failed,warning=failed)
  }),fill=TRUE)
}
setDTthreads(1L)
RNGkind("L'Ecuyer-CMRG"); set.seed(16901)
nboot <- 2000L
est <- one(0L)
stopifnot(all(est$issue==""))
boot <- rbindlist(parallel::mclapply(seq_len(nboot),one,mc.cores=5L,mc.set.seed=TRUE),fill=TRUE)
stopifnot(nrow(boot)==nboot*2,all(est$issue==""))

changes <- rbindlist(lapply(c("rna","count","difference"),function(k){
  ci <- boot[issue=="",.(valid=.N,attempted=nboot,lower=quantile(get(k),.025),upper=quantile(get(k),.975)),by=grade]
  merge(est[,.(grade,comparison=k,delta=get(k))],ci,by="grade")
}))
write_tab(changes,"paired_changes")
# Check selection in the same pathology profiles as the main paired analysis.
y <- copy(allpath[is.finite(mitoses)])
y[,hasRNA:=as.integer(id %in% p$id)]
y[,stage_ib:=as.integer(stage=="IB")]
stopifnot(nrow(y)==330L,sum(y$hasRNA)==222L,all(y$hasRNA==y$rna))
ipw <- rbindlist(lapply(c("Recorded","Rebuilt"),function(g) {
  y[,adjust:=if(g=="Recorded") points else points20]
  prop <- glm(hasRNA~factor(cohort)+stage_ib+adjust+mitotic,family=binomial(),data=y)
  stopifnot(prop$converged,all(is.finite(coef(prop))))
  p[,w:=1/fitted(prop)[match(id,y$id)]]
  p[,profile:=if(g=="Recorded") exactstratum else reconstructed]
  rbindlist(lapply(c("replication","mitotic","replication+mitotic"),function(v) {
    m <- coxph(as.formula(paste0("Surv(t2,r2)~",v,"+strata(profile)")),data=p,weights=w,robust=TRUE,ties="efron")
    b <- exp(coef(m)); ci <- exp(confint(m))
    data.table(grade=g,model=if(length(b)==1)"Separate" else "Joint",term=names(b),n=m$n,events=m$nevent,
     HR=b,lower=ci[,1],upper=ci[,2],max_weight=max(p$w),effective_n=sum(p$w)^2/sum(p$w^2))
  }))
}))
write_tab(ipw,"profile_weighted")
