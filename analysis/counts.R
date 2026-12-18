source("lib/cohorts.R")
source("lib/primary.R")
p <- copy(f[is.finite(mitotic)])
stopifnot(nrow(p)==222L,all(p$stage_ib==(p$stage=="IB")),all(p$study %in% c("Boston","TX")),!anyNA(p[,..markers]))
separate_joint <- function(y,lb,j,w="0-2",profile=FALSE,b="mitotic",adj=covs){
  st <- if(profile) "exactstratum" else "cohort"
  if(profile) adj <- NULL
  vv <- c(j,b)
  a <- rbind_all(lapply(list(j,b,vv),function(t) fitrow(y,if(length(t)>1)"joint" else "separate",v=t,adj=adj,pop=lb,period=w,strat=st)))
  a[,c("marker","baseline"):=.(j,if(profile)"exact" else paste(adj,collapse=" + "))]
  a
}
z <- list(All=p,Boston=p[study=="Boston"],TRACERx=p[study=="TX"])
sub <- rbind_all(lapply(names(z),function(k) rbind_all(lapply(c("0-2","0-5"),function(w)
  rbind_all(lapply(c(FALSE,TRUE),function(e)separate_joint(z[[k]],k,"replication",w,e)))))))
stopifnot(!any(nzchar(sub$warning)),all(is.finite(sub$HR)))
write_tab(sub,"paired_studies")
more <- rbind_all(lapply(markers,function(v)rbind_all(lapply(c("0-2","0-5"),function(w)separate_joint(p,"Paired",v,w)))))
k <- p[is.finite(Ki67)]
ki <- rbind_all(lapply(c("replication","mitotic","MKI67"),function(v)separate_joint(k,"IHC and both assays",v,b="Ki67")))
stopifnot(all(more$warning==""),all(ki$warning==""))
write_tab(rbind_all(list(more,ki)),"paired_markers")
# A descriptive check of discordant measurements without fitting an outcome-selected threshold.
p[,above:=as.integer(mitoses>median(mitoses)),by=cohort]
stopifnot(all(p[,median(mitoses),by=cohort]$V1==3))
p[,status:=factor(fifelse(t5<=early,e5,0),levels=0:3)]
describe <- function(d){
  z <- survfit(Surv(t2,status)~1,data=d)
  cm <- tail(z$pstate[,2],1)
  data.table(patients=nrow(d),events=sum(d$r2),deaths=sum(d$status==2),second=sum(d$status==3),
             early_censored=sum(d$t2<early & d$status==0),incidence=cm)
}
groups <- rbind_all(list(p[,describe(.SD),by=.(rep_hi,above)][,study:="Combined"],
                          p[,describe(.SD),by=.(study,rep_hi,above)]))
write_tab(groups,"paired_discordance")
# Reweight paired cases by the probability of having RNA among patients with counts.
y <- copy(allpath[is.finite(mitoses)])
y[,hasRNA:=as.integer(id %in% p$id)]
stopifnot(nrow(y)==330L,sum(y$hasRNA)==222L,all(y$hasRNA==y$rna))
y[,stage_ib:=as.integer(stage=="IB")]
prop <- glm(hasRNA~factor(cohort)+stage_ib+points+mitotic,family=binomial(),data=y)
stopifnot(prop$converged,all(is.finite(coef(prop))))
y[,prob:=fitted(prop)]
sel <- y[,.(n=.N,events=sum(r2),median_count=median(mitoses),stage_IB=sum(stage_ib),points_mean=mean(points),
    min_probability=min(prob),max_probability=max(prob)),by=.(cohort,hasRNA)]
write_tab(sel,"selection_counts")
p[,w:=1/y$prob[match(id,y$id)]]
stopifnot(all(is.finite(p$w)),all(p$w>=1))
iw <- rbind_all(lapply(list("replication","mitotic",c("replication","mitotic")),function(m) {
  mod <- coxph(reformulate(c(m,"stage_ib","points","strata(cohort)"),"Surv(t2,r2)"),data=p,weights=w,robust=TRUE)
  ci <- exp(confint(mod)[m,,drop=FALSE])
  data.table(model=if(length(m)==1)"separate" else "joint",term=m,n=nrow(p),events=sum(p$r2),HR=exp(coef(mod)[m]),
  lower=ci[,1],upper=ci[,2],max_weight=max(p$w),effective_n=sum(p$w)^2/sum(p$w^2))
}))
write_tab(iw,"paired_weighted")
# Freeze models before reading TCGA outcomes. Analogous variables only; no TCGA refit.
specs <- list(substage="stage_ib",RNA=c("stage_ib","replication"),count=c("stage_ib","mitotic"),both=c("stage_ib","mitotic","replication"))
frozen <- rbind_all(lapply(c("0-2","0-5"),function(t) rbind_all(lapply(names(specs),function(j) {
    fitrow(p,j,v=specs[[j]],adj=NULL,period=t,pop="paired")
}))))
stopifnot(nrow(frozen)==16,all(frozen$warning==""),all(is.finite(frozen$beta)))
write_tab(frozen,"frozen")
