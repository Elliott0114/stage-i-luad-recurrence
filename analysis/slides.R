source("lib/cohorts.R")
u <- merge(read_data("slides"),fread(file.path(lo,"tcga_gene_scores.tsv")),by="subject")
stopifnot(nrow(u)==276L,!anyDuplicated(u$subject),all(is.finite(u$replication)))
u[,id:=subject]
u[,cohort:="TCGA"]
u[,stage_ib:=as.integer(stage=="IB")]
u[,high:=as.integer(human_grade==3)]
u[,mitotic:=log1p(HSC)]
u[,whole:=log1p(WSC)]
a <- u[is.finite(HSC)]
scale_cols <- c(markers,"mitotic","whole")
scales <- a[,rbind_all(lapply(scale_cols,function(s)data.table(term=s,centre=mean(get(s)),scale=sd(get(s)),median=median(get(s)))))]
write_tab(scales,"tcga_scales")
a[,(scale_cols):=lapply(.SD,zscore),.SDcols=scale_cols]
a[,rep_hi:=as.integer(replication>median(replication))]
a[,above:=as.integer(HSC>median(HSC))]
timing <- function(x) {
  x <- copy(x)
  x[,t5:=pmin(days,5*365.25)]
  x[,t2:=pmin(days,2*365.25)]
  x[,rec:=as.integer(event==1&days<=5*365.25)]
  x[,r2:=as.integer(event==1&days<=2*365.25)]
  x
}
b <- a[stage!="I"]
y <- timing(b[days>0])
z <- timing(b[dfitime>0 & !is.na(dfi)][,c("days","event"):=.(dfitime,dfi)])
stopifnot(nrow(a)==251L,nrow(y)==188L,nrow(z)==182L,sum(y$r2)==33L,sum(z$r2)==38L)
sets <- list(Documented=y,R0=y[r0==1],STAS=y[!is.na(stas)],Grade=y[!is.na(high)],DFI=z)
corr <- function(x,lab,g,h){
  rho <- function(xx)cor(xx[[g]],xx[[h]],method="spearman")
  boot <- replicate(2000,rho(x[sample.int(nrow(x),replace=TRUE)]))
  data.table(sample=lab,n=nrow(x),RNA=g,measure=h,rho=rho(x),lower=quantile(boot,.025),upper=quantile(boot,.975))
}
set.seed(161240)
cs <- rbind_all(c(lapply(markers,function(m)corr(a,"All",m,"HSC")),list(corr(a,"All","replication","WSC"),
         corr(a[wsi_obj_power==40],"40x","replication","HSC")),
         lapply(names(sets),function(i)corr(sets[[i]],i,"replication","HSC"))))
write_tab(cs,"tcga_rho")
# Refitted estimates describe association, separate from transporting the fixed ranking below.
tt <- rbind_all(lapply(names(sets),function(k) {
  x <- sets[[k]]
  adj <- c("stage_ib",switch(k,STAS="stas",Grade="high",NULL))
  rbind_all(lapply(c("0-2","0-5"),function(w){
    v <- if(k=="Documented" & w=="0-2")markers else "replication"
    rbind_all(lapply(v,function(m) {
      models <- list(RNA=m,count="mitotic",both=c(m,"mitotic"))
      if(k=="Documented" && m=="replication") models <- c(models,list(whole="whole",with_whole=c("replication","whole")))
      rbind_all(lapply(names(models),function(j){
         h <- fitrow(x,j,v=models[[j]],adj=adj,pop=k,period=w)
         h[,marker:=m]
         h
      }))
    }))
  }))
}))
stopifnot(all(tt$warning==""),all(is.finite(tt$HR)))
write_tab(tt,"tcga_cox")
# Patients and outcomes in the test set cannot change the coefficients.
fr <- fread(file.path(tab,"frozen.tsv"))
transfer <- function(x,w,k){
  tm <- if(w=="0-2")x$t2 else x$t5
  ev <- if(w=="0-2")x$r2 else x$rec
  idx <- which(outer(tm,tm,"<") | (outer(tm,tm,"==") & outer(ev,ev,">")),arr.ind=TRUE)
  idx <- idx[ev[idx[,1]]==1,,drop=FALSE]
  models <- c("substage","RNA","count","both")
  cmp <- c(1L,1L,1L,3L)
  mat <- sapply(models,function(j){
    h <- fr[window==w & model==j]
    eta <- drop(as.matrix(x[,h$term,with=FALSE])%*%h$beta)
    credit <- (1+sign(eta[idx[,1]]-eta[idx[,2]]))/2
    observed <- concordance(Surv(tm,ev)~eta,reverse=TRUE)
    stopifnot(abs(mean(credit)-observed$concordance)<1e-9)
    credit
  })
  obs <- colMeans(mat)
  bo <- replicate(2000,{
    wt <- tabulate(sample.int(nrow(x),replace=TRUE),nbins=nrow(x))
    ww <- wt[idx[,1]]*wt[idx[,2]]
    drop(crossprod(ww,mat))/sum(ww)
  })
  stopifnot(all(is.finite(bo)))
  l <- function(v)apply(v,1,quantile,.025)
  h <- function(v)apply(v,1,quantile,.975)
  ind <- c(1:4,4)
  cmp <- c(cmp,2)
  diff <- bo[ind,]-bo[cmp,]
  data.table(sample=k,horizon=w,patients=nrow(x),events=sum(ev),pairs=nrow(idx),model=models[ind],
    C=obs[ind],lower=l(bo)[ind],upper=h(bo)[ind],reference=models[cmp],delta=obs[ind]-obs[cmp],
    delta_low=l(diff),delta_high=h(diff),draws=ncol(bo))
}
set.seed(186644)
ttc <- rbind_all(lapply(c("Documented","DFI","R0"),function(k)
    rbind_all(lapply(c("0-2","0-5"),function(w)transfer(sets[[k]],w,k)))))
write_tab(ttc,"tcga_c")
# Descriptive breakdown, without assuming that a last contact is a disease assessment.
qc <- function(x,tag){
  data.table(group=tag,n=nrow(x),IA=sum(x$stage=="IA"),IB=sum(x$stage=="IB"),R0=sum(x$r0),
    median_HSC=median(x$HSC),HSC_Q1=quantile(x$HSC,.25),HSC_Q3=quantile(x$HSC,.75),mean_RNA=mean(x$replication),
    recurrence2=sum(x$event==1&x$days<=early,na.rm=TRUE),exits_before2=sum(x$event==0 & x$days<early,na.rm=TRUE),
    at_two_years=sum(x$days>=early,na.rm=TRUE),second_first2=sum(x$category=="new_primary"&x$days<=early,na.rm=TRUE))
}
write_tab(rbind_all(list(qc(a,"Paired"),qc(y,"Documented"),qc(b[is.na(days)|days<=0],"Exclusions at known stage"),qc(y[r0==1],"R0"))),"tcga_characteristics")
groups <- y[,{
   fit <- survfit(Surv(t2,r2)~1)
   list(patients=.N,events=sum(r2),early_censored=sum(t2<early&r2==0),risk=1-tail(fit$surv,1))
},by=.(above,rep_hi)]
write_tab(groups,"tcga_discordance")
fwrite(a[,.(HSC,WSC,replication,stage,valid=stage!="I"&days>0)],file.path(lo,"scatter.tsv"),sep="\t")
fwrite(y[,.(id,stage_ib,t2,r2,t5,rec,mitotic,replication,E2F,G2M,MKI67,stas,high,r0,HSC,WSC)],file.path(lo,"external_check.tsv"),sep="\t")
flow <- list("Stage I RNA"=u,"Hotspot count"=a,"Known substage"=b,"Recurrence analysis"=y)
write_tab(rbind_all(lapply(names(flow),function(lbl){
  x <- flow[[lbl]]
  data.table(group=lbl,n=nrow(x),IA=sum(x$stage=="IA"),IB=sum(x$stage=="IB"),
             R0=sum(x$r0==1,na.rm=TRUE),available=sum(x$days>0,na.rm=TRUE))
})),"tcga_flow")
