source("lib/io.R")
suppressPackageStartupMessages(library(survival))
early <- 365.25 * 2
horizon <- 365.25 * 5
markers <- c("replication","E2F","G2M","MKI67")
covs <- c("stage","points")
clinical <- read_data("resections")
rna <- fread(file.path(lo,"rna.tsv"))
stopifnot(nrow(clinical)==454L,!anyDuplicated(clinical$id),all(clinical$rna==(clinical$id %in% rna$id)))
clinical[,stage:=factor(stage,levels=c("IA","IB","I_unspecified"))]
clinical[,study:=ifelse(cohort %in% c("BD","BV"),"Boston",cohort)]
clinical[,stage_ib:=as.integer(stage=="IB")]
clinical[,high:=as.integer(g3==3)]
clinical[,hg_percent:=solid+micropapillary+cribriform+fcoalesce(as.numeric(fused),0)]
clinical[,sum_pct:=hg_percent+lepidic+papillary+acinar]
clinical[,hg20:=as.integer(hg_percent>=20)]
clinical[,points:=2*high+stas+vpi+lvi]
clinical[,points20:=2*hg20+stas+vpi+lvi]
clinical[,risk:=factor(fcase(points==0,"Low",points<=2,"Intermediate",default="High"),levels=c("Low","Intermediate","High"))]
clinical[,combo:=paste(high,stas,vpi,lvi,sep="")]
clinical[,exactstratum:=interaction(cohort,combo,stage,drop=TRUE)]
clinical[,stagestratum:=interaction(cohort,stage,drop=TRUE)]
clinical[,t5:=pmin(days,horizon)]
clinical[,e5:=ifelse(days<=horizon,event,0L)]
clinical[,rec:=as.integer(e5==1)]
clinical[,t2:=pmin(t5,early)]
clinical[,r2:=as.integer(rec==1 & t5<=early)]
clinical[,Ki67:=zscore(ki67),by=cohort]
allpath <- copy(clinical)
allpath[,mitotic:=zscore(log1p(mitoses)),by=cohort]
f <- clinical[rna==1]
f <- cbind(f,rna[match(f$id,id),..markers])
f[,rep_hi:=as.integer(replication>median(replication)),by=cohort]
f[,mitotic:=zscore(log1p(mitoses)),by=cohort]
f[,Ki67:=zscore(ki67),by=cohort]
stopifnot(nrow(f)==345L,sum(f$r2)==37L,sum(f$rec)==60L,sum(is.finite(f$mitotic))==222L)
ext <- fread(file.path(lo,"external.tsv"))
ext[,stage:=factor(stage,levels=c("IA","IB","T1N0M0"))]
ext[,t5:=pmin(days,horizon)]
ext[,rec:=as.integer(event==1 & days<=horizon)]
ext[,t2:=pmin(days,early)]
ext[,r2:=as.integer(event==1 & days<=early)]
stopifnot(nrow(ext)==355L,!anyDuplicated(ext$id),sum(ext$r2)==46L)
# All adjustments are specified by name. Use separate baseline hazards for each series.
fitrow <- function(x,name,v="replication",adj=covs,pop="RNA",period="0-2",strat="cohort",terms=v,
                   endpoint=NULL) {
  u <- copy(x)
  if(period=="2-5") u <- u[t5>early]
  tm <- switch(period,"0-2"="t2","2-5"="t5","0-5"="t5")
  ev <- switch(period,"0-2"="r2","2-5"="rec","0-5"="rec")
  if(!is.null(endpoint)) ev <- endpoint
  u[,stay:=get(tm)-ifelse(period=="2-5",early,0)]
  u[,fail:=get(ev)]
  needed <- unique(c(v,adj,strat,"stay","fail"))
  u <- droplevels(u[complete.cases(u[,..needed])])
  stopifnot(all(u$stay>0),!anyDuplicated(u$id))
  if (sum(u$fail)<3) return(NULL)
  adj <- adj[vapply(adj,function(k) uniqueN(u[[k]])>1,logical(1))]
  rhs <- c(v,adj,if(!is.null(strat) && uniqueN(u[[strat]])>1) paste0("strata(",strat,")"))
  if(!length(rhs)) return(NULL)
  warn <- character()
  m <- withCallingHandlers(coxph(reformulate(rhs,response="Surv(stay,fail)"),data=u,ties="efron",
                              x=TRUE,y=TRUE),warning=function(w){
      warn <<- c(warn,conditionMessage(w)); invokeRestart("muffleWarning")})
  b <- coef(m)
  s <- sqrt(diag(vcov(m)))
  z <- data.table(population=pop,window=period,model=name,term=names(b),n=m$n,events=m$nevent,
      beta=as.numeric(b),se=as.numeric(s),HR=exp(b),lower=exp(b-qnorm(.975)*s),upper=exp(b+qnorm(.975)*s),
      p=2*pnorm(-abs(b/s)),loglik=m$loglik[2],formula=paste(rhs,collapse="+"),
      warning=paste(warn,collapse=" | "))
  if (!is.null(terms)) z <- z[term %in% terms]
  z
}
pool <- function(q,lab) {
  w <- 1/q$se^2
  k <- nrow(q)
  beta <- weighted.mean(q$beta,w)
  se <- sqrt(1/sum(w))
  Q <- sum(w*(q$beta-beta)^2)
  tau2 <- max(0,(Q-k+1)/(sum(w)-sum(w^2)/sum(w)))
  rbind_all(lapply(c("common","random_DL"),function(typ) {
    w <- 1/(q$se^2+if(typ=="common") 0 else tau2)
    b <- weighted.mean(q$beta,w)
    s <- sqrt(1/sum(w))
    data.table(set=lab,method=typ,window=q$window[1],term=q$term[1],k=k,n=sum(q$n),events=sum(q$events),
        beta=b,se=s,HR=exp(b),lower=exp(b-qnorm(.975)*s),upper=exp(b+qnorm(.975)*s),
        p=2*pnorm(-abs(b/s)),Q=Q,Qp=pchisq(Q,k-1,lower.tail=FALSE),I2=max(0,1-(k-1)/Q),tau2=tau2)
  }))
}
