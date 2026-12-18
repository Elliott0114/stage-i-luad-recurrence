source("lib/cohorts.R")
b <- read_data("boston_grade")
b[,pct:=solid+micropapillary+cribriform]
b[,rebuilt:=as.integer(pct>=20)]
b[,RNA:=as.integer(id %chin% f$id)]
matched <- allpath[study=="Boston"]
i <- match(matched$id,b$id)
stopifnot(nrow(b)==232L, !anyDuplicated(b$id), sum(b$follow_up)==231,
          setequal(b[follow_up==1,id],matched$id),all(matched$g3==b$grade[i]),
          all(matched$hg_percent==b$pct[i]),sum(b$RNA)==148)
write_tab(b[,.(n=.N,below20=sum(pct<20),at20=sum(pct==20),above20=sum(pct>20),
            RNA=sum(RNA),upgraded_RNA=sum(RNA==1 & grade<3 & rebuilt==1)),by=.(grade,pattern)][order(grade,pattern)],"boston_audit")
# Standardise on all evaluable counts within each series for the selection analysis.
a <- allpath[is.finite(mitotic)]
stopifnot(nrow(a)==330L,sum(a$rna)==222L)
sets <- list(All=a,Boston=a[study=="Boston"],TRACERx=a[study=="TX"],
             Paired=a[rna==1],No_RNA=a[rna==0])
values <- rbindlist(lapply(names(sets),function(k){
  d <- copy(sets[[k]])
  rbindlist(lapply(c("Rebuilt","Recorded"),function(g){
    d[,gr:=if(g=="Rebuilt")hg20 else high]
    d[,score:=2*gr+stas+vpi+lvi]
    d[,pr:=interaction(cohort,stage,gr,stas,vpi,lvi,drop=TRUE)]
    r <- rbind(fitrow(d,"Points","mitotic",adj=c("stage","score"),pop=k),
               fitrow(d,"Profile","mitotic",adj=NULL,pop=k,strat="pr"))
    info <- d[,.(n=sum(r2==1 & t2<max(t2))+as.integer(sum(t2==max(t2))>1)*sum(r2==1 & t2==max(t2))),by=pr]
    r[,grade:=g]
    r[,informative:=ifelse(model=="Profile",sum(info$n),events)]
    r
  }))
}))
stopifnot(all(values$warning==""))
write_tab(values,"all_counts")
# Full available follow-up, with no cut at two or five years.
longitudinal <- function(g){
  d <- copy(f)
  d[,gr:=if(g=="Rebuilt")hg20 else high]
  d[,pr:=interaction(cohort,stage,gr,stas,vpi,lvi,drop=TRUE)]
  d[,failure:=as.integer(event==1)]
  d[,in_risk_set:=failure==1 & (days<max(days) | sum(days==max(days))>1),by=pr]
  m <- coxph(Surv(days,failure)~replication+tt(replication)+strata(pr),data=d,
             tt=function(x,t,...)x*log(t/early),ties="efron")
  t <- sort(unique(c(seq(.5,7.5,.05),d[in_risk_set==TRUE,range(days)]/365.25)))
  t <- t[t>=min(d$days[d$in_risk_set])/365.25 & t<=max(d$days[d$in_risk_set])/365.25]
  x <- rbind(1,log(t/2))
  v <- drop(coef(m)%*%x)
  se <- sqrt(colSums(x*(vcov(m)%*%x)))
  b <- coef(m)[2]*log(2)
  s <- sqrt(vcov(m)[2,2])*log(2)
  data.table(grade=g,year=t,n=m$n,events=m$nevent,informative=sum(d$in_risk_set),
    at_risk=sapply(t,function(y)sum(d$days>=y*365.25)),HR=exp(v),lower=exp(v-1.96*se),upper=exp(v+1.96*se),
    doubling=exp(b),doubling_low=exp(b-1.96*s),doubling_high=exp(b+1.96*s),p=2*pnorm(-abs(b/s)))
}
write_tab(rbindlist(lapply(c("Rebuilt","Recorded"),longitudinal)),"continuous_time")
# Compare the patient median and individual regions using the same fixed series median.
z <- fread(file.path(lo,"regional.tsv"))
z <- z[id %chin% f[cohort=="TX",id]]
pt <- z[,.(med=median(replication),lo=min(replication),hi=max(replication),regions=.N),by=id]
cutoff <- median(pt$med)
tx <- merge(pt,f[cohort=="TX",.(id,rep_hi,mitoses)],by="id")
stopifnot(all(tx$rep_hi==(tx$med>cutoff)))
tx[,cross:=lo<=cutoff & hi>cutoff]
tx[,group:=fcase(!is.finite(mitoses),"Missing",rep_hi==1 & mitoses<=3,"High RNA / low count",
             rep_hi==0 & mitoses>3,"Low RNA / high count",default="Concordant")]
write_tab(tx[,.(patients=.N,regions=sum(regions),multiregion=sum(regions>1),crossing=sum(cross)),by=group],"sampling_discordance")
# Equalise region counts by averaging over all two-region choices per patient.
di <- z[,.(n=.N,nh=sum(replication>cutoff)),by=id][n>=2]
di <- merge(di,tx[is.finite(mitoses),.(id,group,med)],by="id")
di[,pair_fraction:=nh*(n-nh)/choose(n,2)]
di[,status:=ifelse(group=="Concordant","Concordant","Discordant")]
write_tab(di[,.(patients=.N,pair_disagreement=mean(pair_fraction),
                median_distance=median(abs(med-cutoff))/sd(tx$med)),by=status],"regional_pairs")
# Check the log-time interaction with a separate start-stop representation.
f[,pr:=interaction(cohort,stage,hg20,stas,vpi,lvi,drop=TRUE)]
f[,fail:=as.integer(event==1)]
ss <- survSplit(Surv(days,fail)~replication+pr+cohort+stage+points20,data=f,cut=sort(unique(f[fail==1,days])))
ss$tx <- ss$replication*log2(ss$days/early)
a <- coxph(Surv(tstart,days,fail)~replication+tx+strata(pr),data=ss)
b <- coxph(Surv(tstart,days,fail)~replication+tx+stage+points20+strata(cohort),data=ss)
stopifnot(abs(exp(coef(a)[2])-longitudinal("Rebuilt")$doubling[1])<1e-8)
write_tab(data.table(HR=exp(coef(b)[2]),lower=exp(confint(b)[2,1]),upper=exp(confint(b)[2,2])),"time_points")
