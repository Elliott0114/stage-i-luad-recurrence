# Partition each risk interval once, at two years. Patients who enter the second risk set have
# remained under observation and recurrence-free through year 2. The two-year split was chosen after inspecting the time course.
suppressPackageStartupMessages(library(survival))
wald_row <- function(fit,contrasts) {
  L <- matrix(0,nrow=length(coef(fit)),ncol=ncol(contrasts),dimnames=list(names(coef(fit)),colnames(contrasts)))
  L[rownames(contrasts),] <- contrasts
  stopifnot(all(is.finite(coef(fit))))
  beta <- as.numeric(crossprod(L,coef(fit)))
  se <- sqrt(diag(crossprod(L,vcov(fit)%*%L)))
  stopifnot(min(se)>0)
  data.table(term=colnames(L),beta=beta,se=se,HR=exp(beta),lower=exp(beta-qnorm(.975)*se),
             upper=exp(beta+qnorm(.975)*se),p=2*pnorm(-abs(beta/se)))
}
time_effect <- function(a,feature,covars,label,pop,split_point=730.5) {
  keep <- c("id","cohort","t5","rec",feature,covars)
  u <- copy(a[,..keep])
  u <- droplevels(u[complete.cases(u)])
  stopifnot(!anyDuplicated(u$id),is.numeric(u[[feature]]),all(u$t5>0),all(u$rec %in% 0:1))
  u[,expo:=get(feature)]
  covars <- covars[vapply(covars,function(k) uniqueN(u[[k]])>=2L,logical(1))]
  extra <- c(covars,if(uniqueN(u$cohort)>1) "strata(cohort)")
  ne <- sum(u$t5<=split_point & u$rec==1)
  nl <- sum(u$t5>split_point & u$rec==1)
  early_n <- nrow(u)
  late_n <- sum(u$t5>split_point)
  if (min(ne,nl)<2) return(NULL)
  z <- as.data.table(survSplit(Surv(t5,rec)~.,data=as.data.frame(u),cut=split_point,
                        episode="interval",start="t0"))
  stopifnot(nrow(z)==early_n+late_n,sum(z$rec)==sum(u$rec),all(z$t0<z$t5))
  z[,early:=expo*(interval==1)]
  z[,late:=expo*(interval==2)]
  rhs <- function(v,surv) reformulate(c(v,extra),response=surv)
  f0 <- coxph(rhs("expo","Surv(t5,rec)"),data=u,ties="efron",x=TRUE,y=TRUE)
  check <- coxph(rhs("expo","Surv(t0,t5,rec)"),data=z,ties="efron")
  stopifnot(max(abs(coef(f0)-coef(check)))<1e-6)
  ph <- cox.zph(f0,terms=FALSE)
  fit <- coxph(rhs(c("early","late"),"Surv(t0,t5,rec)"),data=z,ties="efron",x=TRUE,y=TRUE)
  stopifnot(fit$nevent==f0$nevent)
  L <- rbind(early=c(1,0,-1),late=c(0,1,1))
  colnames(L) <- c("year_0_2","year_2_5","late_over_early")
  effect <- rbind(wald_row(f0,matrix(1,1,1,dimnames=list("expo","year_0_5"))),wald_row(fit,L))
  effect[,c("population","model","exposure","n","events","n_over2","events_early","events_late"):=
            .(pop,label,feature,early_n,ne+nl,late_n,ne,nl)]
  effect[,c("ph_p","ph_global","change_LRT_p"):=.(ph$table["expo","p"],ph$table["GLOBAL","p"],
             pchisq(2*(fit$loglik[2]-f0$loglik[2]),df=1,lower.tail=FALSE))]
  effect[,adjustment:=paste(extra,collapse="+")]
  effect
}
