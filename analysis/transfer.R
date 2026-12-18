source("lib/cohorts.R")
source("lib/primary.R")
tr <- f[is.finite(mitotic)]
# TSS_Info of TCGA-CDR. Exclude possible source institutions, retaining unknown donors.
v <- merge(read_data("slides"),fread(file.path(lo,"tcga_gene_scores.tsv")),by="subject")[is.finite(HSC)]
v[,id:=subject]
v[,cohort:="TCGA"]
v[,stage_ib:=as.integer(stage=="IB")]
v[,overlap:=exclude_site==1]
stopifnot(sum(v$overlap)==23L)
v[,c("t2","r2"):=.(pmin(days,early),as.integer(days<=early & event==1))]
y <- copy(v[overlap==FALSE])
y[,c("replication","mitotic"):=.(zscore(replication),zscore(log1p(HSC)))]
te <- y[days>0&stage!="I"]
rc <- function(r) c(hot=cor(r$replication,r$HSC,method="spearman"),whole=cor(r$replication,r$WSC,method="spearman"))
set.seed(15603656)
rhov <- rbind_all(lapply(list(v,y),function(x){
   o <- rc(x)
   a <- replicate(2000,rc(x[sample.int(nrow(x),replace=TRUE)]))
   g <- rbind(a,a[1,]-a[2,])
   data.table(n=nrow(x),measure=c("hotspot","whole","difference"),estimate=c(o,o[1]-o[2]),lower=apply(g,1,quantile,.025),upper=apply(g,1,quantile,.975))
}))
write_tab(rhov,"tcga_hotspot")
loco <- rbind_all(lapply(list("replication","mitotic",c("replication","mitotic")),function(j)fitrow(te,"Sites excluded",v=j,adj="stage_ib",pop="TCGA")))
write_tab(loco,"tcga_exclude")
safe <- fread(file.path(lo,"external_check.tsv"))
safe[,cohort:="TCGA"]
fr <- fread(file.path(tab,"frozen.tsv"))[window=="0-2"]
modelnames <- c("substage","RNA","count","both")
rho <- rbind_all(lapply(list(safe,te),function(x){
  rbind_all(lapply(modelnames,function(k){
    b <- fr[model==k]
    eta <- drop(as.matrix(x[,b$term,with=FALSE])%*%b$beta)
    d <- function(key)concordance(Surv(t2,r2)~eta,data=x,reverse=TRUE,timewt=key)$concordance
    data.table(n=nrow(x),events=sum(x$r2),model=k,Harrell=d('n'),Uno=d('n/G2'))
  }))
}))
write_tab(rho,"tcga_robust_c")
# Refit on bootstrap training data and test on an independent bootstrap of the target sample.
# Existing model matrix (including series scales) is held fixed.
getpairs <- function(x){
  tm <- x$t2
  ev <- x$r2
  a <- which((outer(tm,tm,'<') | (outer(tm,tm,'==')&outer(ev,ev,'>')))&
        outer(x$cohort,x$cohort,'=='),arr.ind=TRUE)
  a[ev[a[,1]]==1,,drop=FALSE]
}
estimate <- function(xx,yy,ss,ids,j){
  fit <- coxph.fit(xx[ids,j,drop=FALSE],yy[ids,],ss[ids],rep(0,length(ids)),NULL,coxph.control(),
            NULL,"efron",rownames=as.character(ids),resid=FALSE)
  b <- fit$coefficients
  if(any(!is.finite(b))||max(abs(b))>15)stop("unstable")
  b
}
resample <- function(ix)unlist(lapply(ix,function(j)sample(j,length(j),replace=TRUE)),use.names=FALSE)
spe <- lapply(modelnames,function(k)fr[model==k,term])
xx <- as.matrix(tr[,.(stage_ib,mitotic,replication)])
yy <- Surv(tr$t2,tr$r2)
ss <- as.integer(factor(tr$cohort))
ix <- split(seq_len(nrow(tr)),ss)
doub <- function(test,tag){
  zz <- as.matrix(test[,.(stage_ib,mitotic,replication)])
  ps <- getpairs(test)
  run <- function(i){
    ids <- if(i==0)seq_len(nrow(tr)) else resample(ix)
    wt <- if(i==0)rep(1,nrow(test)) else tabulate(sample.int(nrow(test),replace=TRUE),nbins=nrow(test))
    wt <- wt[ps[,1]]*wt[ps[,2]]
    a <- sapply(spe,function(j){
      b <- estimate(xx,yy,ss,ids,j)
      eta <- drop(zz[,j,drop=FALSE]%*%b)
      sum(wt*(1+sign(eta[ps[,1]]-eta[ps[,2]])))/(2*sum(wt))
    })
    c(a,a[4]-a[3],a[2]-a[1],a[4]-a[2],a[4]-a[3]-a[2]+a[1])
  }
  o <- run(0)
  stopifnot(max(abs(o[1:4]-rho[n==nrow(test),Harrell]))<1e-10)
  boot <- replicate(2000,tryCatch(run(1),warning=function(c)rep(NA_real_,8),error=function(c)rep(NA_real_,8)))
  ok <- colSums(!is.finite(boot))==0
  stopifnot(sum(ok)>1700)
  data.table(sample=tag,n=nrow(test),events=sum(test$r2),measure=c(modelnames,"both minus count","RNA minus substage","both minus RNA","difference of gains"),
           estimate=o,lower=apply(boot[,ok],1,quantile,.025),upper=apply(boot[,ok],1,quantile,.975),usable=sum(ok),attempted=2000)
}
set.seed(130861)
rr <- rbind_all(list(doub(safe,"Documented"),doub(te,"Sites excluded")))
write_tab(rr,"tcga_refit_c")
# Compare alternative RNA markers on the same 222 subjects, keeping the Boston series together.
s <- c(list(pathology=c("stage_ib","points"),count=c("stage_ib","points","mitotic")),
     setNames(lapply(markers,function(m)c("stage_ib","points",m)),markers),
     setNames(lapply(markers,function(m)c("stage_ib","points","mitotic",m)),paste0("plus_",markers)))
xm <- as.matrix(tr[,unique(unlist(s)),with=FALSE])
for (k in unique(tr$study)){
  ii <- which(tr$study!=k)
  stopifnot(!length(intersect(tr$id[ii],tr$id[-ii])))
}
cstats <- function(horizon){
  y <- copy(tr)
  if(horizon=="0-5") y[,c("t2","r2"):=.(t5,rec)]
  yy <- Surv(y$t2,y$r2)
  ps <- getpairs(y)
  assess <- function(ind){
    a <- y[ind]
    pairs <- if(length(unique(ind))==nrow(y))ps else getpairs(a)
    out <- matrix(NA_real_,nrow(a),length(s))
    for(k in c("Boston","TX")){
       test <- a$study==k
       ids <- ind[!test]
       for(i in seq_along(s)){
          b <- estimate(xm,yy,ss,ids,s[[i]])
          out[test,i] <- xm[ind[test],s[[i]],drop=FALSE]%*%b
       }
    }
    gain <- (sign(out[pairs[,1],]-out[pairs[,2],])+1)/2
    list(value=colMeans(gain),gain=gain)
  }
  base <- assess(seq_len(nrow(y)))
  agg <- rbind_all(lapply(c("All","Boston","TX","BD","BV"),function(k){
    sel <- if(k=="All")rep(TRUE,nrow(y)) else (y$study==k|y$cohort==k)
    ix <- sel[ps[,1]]
    data.table(study=k,window=horizon,n=sum(sel),events=sum(y$r2[sel]),pairs=sum(ix),model=names(s),
               C=colMeans(base$gain[ix,,drop=FALSE]),correct=colSums(base$gain[ix,,drop=FALSE]))
  }))
  agg[,ref:=ifelse(startsWith(model,"plus_"),"count","pathology")]
  agg[,delta:=C-C[match(ref,model)],by=study]
  agg
}
cc <- rbind_all(lapply(c("0-2","0-5"),cstats))
write_tab(cc,"paired_concordance")
# Equal substage baseline in both test settings. Paired resampling of all four fitted models.
stage_oos <- function(){
  fm <- list("stage_ib",c("stage_ib","replication"),c("stage_ib","mitotic"),c("stage_ib","mitotic","replication"))
  zz <- as.matrix(tr[,.(stage_ib,mitotic,replication)])
  run <- function(idx) {
    x <- tr[idx,.(cohort,t2,r2,study)]
    ps <- getpairs(x)
    scores <- matrix(NA_real_,nrow(x),4)
    for(k in c("Boston","TX")){
      test <- x$study==k
      for(j in 1:4){
        b <- estimate(zz,yy,ss,idx[!test],fm[[j]])
        scores[test,j] <- zz[idx[test],fm[[j]],drop=FALSE]%*%b
      }
    }
    a <- colMeans((1+sign(scores[ps[,1],]-scores[ps[,2],]))/2)
    c(a,a[4]-a[3],a[2]-a[1],a[4]-a[2],a[4]-a[3]-a[2]+a[1])
  }
  o <- run(seq_len(nrow(tr)))
  set.seed(262610)
  z <- replicate(2000,tryCatch(run(resample(ix)),error=function(e)rep(NA_real_,8),warning=function(e)rep(NA_real_,8)))
  valid <- colSums(!is.finite(z))==0
  stopifnot(sum(valid)>1600)
  data.table(sample="Source studies",n=222,events=27,measure=rr$measure[1:8],estimate=o,
             lower=apply(z[,valid],1,quantile,.025),upper=apply(z[,valid],1,quantile,.975),
             usable=sum(valid),attempted=2000)
}
joint <- rbind_all(list(stage_oos(),rr))
write_tab(joint,"stage_gains")
