# Evaluate fixed readouts on identical risk sets and training partitions.
source("lib/cohorts.R")
d <- merge(f[is.finite(mitotic)],fread(file.path(lo,"panel.tsv")),by="id",sort=FALSE)
panel <- c("replication","CCP","E2F","G2M","MKI67","ORACLE","immune","stroma")
stopifnot(nrow(d)==222,sum(d$r2)==27,!anyNA(d[,..panel]),!anyDuplicated(d$id))
measures <- panel[1:5]
marker_pairs <- combn(measures,2)
write_tab(data.table(first=marker_pairs[1,],second=marker_pairs[2,],
  rho=apply(marker_pairs,2,function(z)cor(d[[z[1]]],d[[z[2]]],method="spearman"))),"intermarker")
d[,pr:=interaction(cohort,stage,hg20,stas,vpi,lvi,drop=TRUE)]
design <- list(Stage="stage_ib",Grade=c("stage_ib","hg20"),Points=c("stage_ib","points20"),
               Count=c("stage_ib","points20","mitotic"),
               Individual=c("stage_ib","hg20","stas","vpi","lvi"),
               IndividualCount=c("stage_ib","hg20","stas","vpi","lvi","mitotic"))
hr <- rbindlist(lapply(panel,function(v){
  x <- rbindlist(lapply(c(names(design),"Profile","Joint"),function(a){
    exact <- a %in% c("Profile","Joint")
    fitrow(d,a,v,if(exact) {if(a=="Joint")"mitotic" else NULL} else design[[a]],
      strat=if(exact)"pr" else "cohort",pop="Paired")
  }))
  x[,rho:=cor(d[[v]],d$mitotic,method="spearman")]
  x
}))
stopifnot(all(hr$warning==""))
write_tab(hr,"panel_association")
# G(t-) is estimated within series. Censoring before two years gets zero weight.
# A documented competing event before two years is a known non-case.
ipcw <- function(t,ev){
   cens <- as.integer(ev==0 & t<early)
   g <- survfit(Surv(t,cens)~1)
   ix <- findInterval(t,g$time,left.open=TRUE)
   (1-cens)/c(1,g$surv)[ix+1]
}
d[,w:=ipcw(t2,event),by=cohort]
stopifnot(all(is.finite(d$w)),abs(sum(d$w)-nrow(d))<.1)
cols <- c("base",panel)
mat <- as.matrix(d[,unique(c(unlist(design),panel)),with=FALSE])
tm <- d$t2
ev <- d$r2
ser <- as.integer(factor(d$cohort))
st <- d$study
wt <- d$w
site <- split(seq_len(nrow(d)),ser)
train_control <- coxph.control()
train <- function(i,vars) {
  tryCatch({
    fit <- coxph.fit(x=mat[i,vars,drop=FALSE],y=Surv(tm[i],ev[i]),strata=ser[i],
      offset=NULL,init=NULL,control=train_control,weights=rep(1,length(i)),method="efron",
      rownames=as.character(i),resid=FALSE,nocenter=c(-1,0,1))
    b <- fit$coefficients
    if(any(!is.finite(b))||max(abs(b))>15)stop("Unstable fit")
    b
  },warning=function(w)NULL,error=function(e)NULL)
}
# Harrell pairs including an event tied in time with a censored observation.
pairs <- function(i,auc=FALSE){
   a <- i[ev[i]==1]
   b <- if(auc)i[ev[i]==0 & wt[i]>0] else i
   ok <- outer(ser[a],ser[b],"==")
   if(!auc)ok <- ok & (outer(tm[a],tm[b],"<") | (outer(tm[a],tm[b],"==") & outer(ev[a],ev[b],">")))
   p <- which(ok,arr.ind=TRUE)
   cbind(a[p[,1]],b[p[,2]])
}
credit <- function(z,p) (1+sign(z[p[,1]]-z[p[,2]]))/2
measure <- function(j) {
  ii <- if(j==0)seq_len(nrow(d)) else unlist(lapply(site,function(i)sample(i,length(i),replace=TRUE)),use.names=FALSE)
  tests <- list(Boston=ii[st[ii]=="Boston"],TRACERx=ii[st[ii]=="TX"])
  pp <- lapply(tests,pairs)
  pn <- vapply(pp,nrow,integer(1))
  rows <- list()
  for (a in names(design)){
    for(v in cols){
      vars <- c(design[[a]],if(v!="base")v)
      total <- brier <- expected <- observed <- okauc <- bad <- numeric(2)
      for(k in 1:2){
        tr <- tests[[3-k]]
        te <- tests[[k]]
        b <- train(tr,vars)
        if(is.null(b)){bad[k] <- 1;next}
        lp <- drop(mat[,vars,drop=FALSE]%*%b)
        total[k] <- sum(credit(lp,pp[[k]]))
        if(j==0){
          # One common training intercept anchoring the mean to the weighted incidence.
          risk <- function(alpha) -expm1(-exp(alpha+lp))
          alpha <- uniroot(function(alpha)sum(wt[tr]*(risk(alpha)[tr]-ev[tr])),c(-80,80),tol=1e-10)$root
          pr <- risk(alpha)[te]
          expected[k] <- sum(wt[te]*pr)
          observed[k] <- sum(wt[te]*ev[te])
          brier[k] <- sum(wt[te]*(pr-ev[te])^2)
          ap <- pairs(te,TRUE)
          w <- wt[ap[,1]]*wt[ap[,2]]
          okauc[k] <- sum(w*credit(lp,ap))
          if(k==1)aw <- numeric(2)
          aw[k] <- sum(w)
        }
      }
      total[bad==1] <- NA_real_
      rows[[paste(a,v)]] <- c(total,sum(total))
      if(j==0){
        stopifnot(all(bad==0))
        fsum <- function(x)c(x,sum(x))
        den <- fsum(vapply(tests,function(te)sum(wt[te]),numeric(1)))
        rows[[paste(a,v)]] <- data.table(baseline=a,marker=v,test=c(names(tests),"Pooled"),
           pairs=fsum(pn),C=fsum(total)/fsum(pn),AUC=fsum(okauc)/fsum(aw),
           Brier=fsum(brier)/den,expected=fsum(expected)/den,observed=fsum(observed)/den)
      }
    }
  }
  if(j==0) return(rbindlist(rows))
  as.vector(t(do.call(rbind,rows)))/c(pn,sum(pn))
}
obs <- measure(0)
stopifnot(all(obs[test=="Pooled",pairs]==1907L))
write_tab(obs,"panel_performance")
contrast <- function(x) {
  scores <- array(x,c(3,length(cols),length(design)))
  array_delta <- sweep(scores,c(1,3),scores[,1,],"-")
  delta <- as.vector(array_delta)
  # Same patients and same bootstrap draws at every step of the comparison.
  c(delta,as.vector(array_delta[,,4]-array_delta[,,3]),as.vector(array_delta[,,4]-array_delta[,,1]),
    as.vector(array_delta[,,6]-array_delta[,,5]))
}
ci_rows <- rbindlist(list(obs[,.(baseline,marker,test)],
  rbindlist(lapply(c("Count-Points","Count-Stage","IndividualCount-Individual"),function(key)
      obs[baseline=="Count",.(baseline=key,marker,test)]))))
ci_rows[,delta:=contrast(obs$C)]
stopifnot(all(ci_rows[marker=="base",delta]==0))
RNGkind("L'Ecuyer-CMRG")
set.seed(20261216)
draws <- do.call(cbind,parallel::mclapply(1:1000,function(j)contrast(measure(j)),mc.cores=4L,mc.set.seed=TRUE))
stopifnot(nrow(draws)==nrow(ci_rows),ncol(draws)==1000)
ci_rows[,valid:=rowSums(is.finite(draws))]
ci_rows[,lower:=apply(draws,1,quantile,.025,na.rm=TRUE)]
ci_rows[,upper:=apply(draws,1,quantile,.975,na.rm=TRUE)]
write_tab(ci_rows[marker!="base"],"panel_intervals")
