source("lib/cohorts.R")
source("lib/primary.R")
absolute <- function(y) {
  y <- copy(y)
  y[,state:=factor(event,levels=0:3,labels=c("censored","recurrence","death","second"))]
  aj <- survfit(Surv(days,state)~1,data=y,conf.type="log-log")
  revkm <- survfit(Surv(days,event==0)~1,data=y)
  tt <- sort(unique(c(0,aj$time[aj$time<=horizon & rowSums(aj$n.event)>0],seq(0,5,.5)*365.25)))
  index <- 1L+findInterval(tt,aj$time)
  nfun <- function(fun) vapply(tt,fun,integer(1))
  risk <- nfun(function(t) sum(y$days>=t))
  val <- function(x,init=0) ifelse(risk>0,c(init,x)[index],NA_real_)
  ret <- data.table(day=tt,year=tt/365.25,n=nrow(y),at_risk=risk,
           recurrence=nfun(function(t) sum(y$days<=t&y$event==1)),
           death=nfun(function(t) sum(y$days<=t&y$event==2)),
           second=nfun(function(t) sum(y$days<=t&y$event==3)),
           censored=nfun(function(t) sum(y$days<t&y$event==0)),
           cif=val(aj$pstate[,"recurrence"]),lower=val(aj$lower[,"recurrence"],NA_real_),
           upper=val(aj$upper[,"recurrence"],NA_real_),
           median_followup_years=as.numeric(summary(revkm)$table["median"])/365.25)
  if(any(y$event==1)) {
    ci <- cmprsk::cuminc(y$days,y$event)[["1 1"]]
    stopifnot(max(abs(ci$est[pmax(1,findInterval(tt,ci$time))]-ret$cif),na.rm=TRUE)<1e-6)
  }
  ret
}
by_group <- function(x,tag,keys=NULL) {
  z <- if(is.null(keys)) absolute(x) else x[,absolute(.SD),by=keys]
  z[,panel:=tag]
  z
}
cif <- rbind_all(list(by_group(f,"RNA"),by_group(f,"series","cohort"),
    by_group(f,"bands","risk"),by_group(f,"marker","rep_hi"),by_group(f,"within",c("risk","rep_hi")),
    by_group(f,"each_band",c("cohort","risk")),
    by_group(allpath,"all_path","risk"),by_group(ext,"array","cohort")))
write_tab(cif,"curves")
write_tab(cif[year %in% c(1,2,5)],"absolute")
paired <- copy(f[is.finite(mitotic)])
paired[,above:=as.integer(mitoses>median(mitoses)),by=cohort]
paired_cif <- by_group(paired,"paired",c("above","rep_hi"))[year<=2]
stopifnot(paired_cif[year==2,sum(n)]==222L,paired_cif[year==2,sum(recurrence)]==27L)
save_work(paired_cif,"paired_curves")
fine <- function(remove_second) {
  a <- copy(f)
  a[,state_code:=ifelse(t5<=early,e5,0L)]
  if(remove_second) a[state_code==3,state_code:=0L]
  a[,state:=factor(state_code,levels=0:3,labels=c("censored","recurrence","death","second"))]
  z <- finegray(Surv(t2,state)~replication+stage+points+strata(cohort)+cohort+id,data=a,etype="recurrence")
  fit <- coxph(Surv(fgstart,fgstop,fgstatus)~replication+stage+points+strata(cohort),
                data=z,weights=fgwt,cluster=id,ties="efron")
  stopifnot(fit$nevent==37L,uniqueN(z$id)==nrow(a),!is.null(fit$naive.var))
  b <- coef(fit)[1]; s <- sqrt(vcov(fit)[1,1])
  data.table(censor_second=remove_second,n=nrow(a),events=fit$nevent,other=sum(a$state_code>1L),
            sHR=exp(b),lower=exp(b-qnorm(.975)*s),upper=exp(b+qnorm(.975)*s),p=2*pnorm(-abs(b/s)))
}
write_tab(rbind(fine(FALSE),fine(TRUE)),"competing")
summary1 <- function(y) {
  base <- data.table(n=nrow(y),female=sum(y$sex=="F"),IA=sum(y$stage=="IA"),IB=sum(y$stage=="IB"),
       unspec=sum(y$stage=="I_unspecified"),early=sum(y$r2),five=sum(y$rec),later=sum(y$rec-y$r2),
       risk_2=sum(y$days>=early),risk_5=sum(y$days>=horizon),death_2=sum(y$days<=early&y$event==2),
       second_2=sum(y$days<=early&y$event==3),loss_2=sum(y$days<early&y$event==0))
  if("points" %in% names(y)) {
    return(cbind(base,y[,.(high=sum(high),count1=sum(g3==1),count2=sum(g3==2),stas=sum(stas),
       vpi=sum(vpi),lvi=sum(lvi),size=med(size_cm),size_l=quantile(size_cm,.25),size_h=quantile(size_cm,.75),
       age_group=10*median(age10),exact_age_missing=sum(is.na(age)),
       ever_pack_record=sum(packyears>0,na.rm=TRUE),pack_missing=sum(is.na(packyears)),
       male=sum(sex=="M"),mitotic=sum(is.finite(mitoses)),ki67=sum(is.finite(ki67)),
       low=sum(points==0),mid=sum(points %in% 1:2),upper=sum(points>2),unknown_surgery=sum(is.na(sublobar)),
       sublobar=sum(sublobar,na.rm=TRUE),tx=sum(adjuvant,na.rm=TRUE),tx_unknown=sum(is.na(adjuvant)))]))
  }
  cbind(base,y[,.(age_median=median(age),age_l=quantile(age,.25),age_h=quantile(age,.75))])
}
summary_all <- rbind_all(list(f[,summary1(.SD),by=cohort],summary1(f)[,cohort:="RNA"],
                               ext[,summary1(.SD),by=cohort]))
write_tab(summary_all,"baseline")
