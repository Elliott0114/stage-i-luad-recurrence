source("lib/cohorts.R")
x <- copy(f)
x[,hg10:=(solid+micropapillary+cribriform+fcoalesce(as.numeric(fused),0))/10]
stopifnot(max(abs(x$hg10*10-x$hg_percent))<1e-7)
x[,reconstructed:=interaction(cohort,stage,hg20,stas,vpi,lvi,drop=TRUE)]
stopifnot(nrow(x)==345L,all(x$t5>0),all(x$hg20==(x$hg_percent>=20)),!anyNA(x$reconstructed),
          all(x$points20==2*x$hg20+x$stas+x$vpi+x$lvi),!anyDuplicated(x$id))
pair <- x[is.finite(mitotic)]
stopifnot(nrow(pair)==222L,all(pair$study %in% c("TX","Boston")))
grade <- x[,.(n=.N,events=sum(r2),recorded=sum(high),rebuilt=sum(hg20),changed=sum(high!=hg20),
        early_changed=sum(r2[high!=hg20]),at20=sum(high!=hg20 & hg_percent==20),
        above20=sum(high!=hg20 & hg_percent>20),paired=sum(!is.na(mitotic)),
        paired_changed=sum(high!=hg20 & !is.na(mitotic))),by=cohort]
stopifnot(sum(grade$changed)==37,sum(grade$paired_changed)==36)
write_tab(grade,"grade_changes")
grades <- c("Recorded","Rebuilt")
horizons <- 1:5
stratum <- function(g) if(g=="Recorded") "exactstratum" else "reconstructed"
sets <- function(d,paired=FALSE) {
    sub <- list(Pooled=d,Boston=d[study=="Boston"],TRACERx=d[study=="TX"],
                BD=d[cohort=="BD"],BV=d[cohort=="BV"])
    if (!paired) sub <- c(sub,list(NYU=d[study=="NYU"],OmitBoston=d[study!="Boston"],
                           OmitNYU=d[study!="NYU"],OmitTX=d[study!="TX"]))
    sub
}
summarise <- function(d,key) {
  risk <- d[,{
     events <- which(r2==1)
     other <- vapply(events,function(i) sum(t2>=t2[i])-1L,integer(1))
     higher <- vapply(events,function(i) sum(t2>=t2[i] & replication<replication[i]),integer(1))
     .(informative=sum(other>0),above=sum(2*higher>other),informative_patients=if(any(other>0)) .N else 0L)
  },by=key]
  list(informative=sum(risk$informative),strata=sum(risk$informative>0),
       members=sum(risk$informative_patients),above=sum(risk$above))
}
estimate <- function(d,sample,label,g,years,adjustment="Profile"){
  a <- copy(d)
  a[,t2:=pmin(t5,years*365.25)]
  a[,r2:=as.integer(e5==1 & t5<=years*365.25)]
  key <- if(adjustment=="Profile")stratum(g) else "cohort"
  adj <- if(adjustment=="Points")c("stage",if(g=="Recorded")"points" else "points20") else NULL
  if(label=="Percentage")adj <- "hg10"
  support <- summarise(a,key)
  terms <- if(sample=="Paired")list("replication","mitotic",c("replication","mitotic")) else list("replication")
  z <- rbind_all(lapply(terms,function(v)fitrow(a,if(length(v)==1)"Separate" else "Joint",
                         v=v,adj=adj,strat=key,pop=label)))
  stopifnot(nrow(z)==if(sample=="Paired") 4L else 1L)
  z[,c("sample","grade","years","adjustment","informative","strata","members","above"):=
         list(sample,g,years,adjustment,support$informative,support$strata,support$members,support$above)]
  # Never present finite-looking coefficients from a fit reporting non-convergence.
  z[,ok:=!nzchar(warning)&is.finite(beta)&is.finite(se)&is.finite(upper)&abs(beta)<=15]
  z[ok==FALSE,c("HR","lower","upper","p","beta","se"):=NA_real_]
  z[,.(sample,population,grade,years,adjustment,model,term,n,events,informative,strata,members,above,
       HR,lower,upper,p,beta,se,ok,warning)]
}
rows <- list()
for(s in c("All","Paired")) {
  studies <- sets(if(s=="All")x else pair,s=="Paired")
  for(k in names(studies))for(g in grades)for(h in if(k=="Pooled") horizons else 2L){
    for(adj in if(s=="Paired"&&k %in% c("Pooled","Boston","TRACERx")&&h %in% c(2,5))c("Profile","Points") else "Profile"){
      rows[[length(rows)+1L]] <- estimate(studies[[k]],s,k,g,h,adj)
    }
  }
}
staging <- rbindlist(list(
  estimate(x[!(stage=="IA" & vpi==1)],"All","Exclude IA with VPI","Rebuilt",2L),
  estimate(x[stage!="I_unspecified"],"All","Known substage","Rebuilt",2L)))
stopifnot(all(staging$ok),all(staging$n==c(342L,319L)))
write_tab(staging,"staging")
support <- rbind_all(lapply(list(x,pair),function(a){
  sets <- lapply(which(a$r2==1),function(i)which(a$reconstructed==a$reconstructed[i] & a$t2>=a$t2[i]))
  use <- sets[lengths(sets)>1]
  data.table(n=nrow(a),events=length(sets),informative=length(use),
             in_risk_sets=uniqueN(unlist(use)),median_comparators=median(lengths(use)-1L))
}))
write_tab(support,"profile_support")
est <- rbindlist(rows)
if(any(!est$ok))print(est[ok==FALSE,.(sample,population,grade,years,adjustment,model,term,warning)])
stopifnot(all(est[population=="Pooled"&years==2]$ok))
write_tab(est,"profile_estimates")
# Same SDs throughout. Re-fit both markers in the same restricted sample.
checks <- list()
for(s in c("All","Paired")) {
  d <- if(s=="All")x else pair
  subsets <- list(ConcordantGrade=d[high==hg20],ExcludeTreated=d[is.na(adjuvant)|adjuvant==0],
                  CompleteSum=d[sum_pct==100],Percentage=d)
  for(k in names(subsets))for(g in if(k=="ConcordantGrade")"Recorded" else grades)
      checks[[length(checks)+1L]] <- estimate(subsets[[k]],s,k,g,2L)
}
sensitivity <- rbindlist(checks)
stopifnot(all(sensitivity$ok))
write_tab(sensitivity,"restrictions")
# Wald test of study heterogeneity on the log-HR scale. The two Boston series share a slope.
between <- est[years==2&population %in% c("Boston","TRACERx","NYU"),{
  stopifnot(all(ok),uniqueN(population)==.N)
  w <- 1/se^2
  q <- sum(w*(beta-weighted.mean(beta,w))^2)
  b <- if(.N==2)beta[population=="TRACERx"]-beta[population=="Boston"] else NA_real_
  width <- qnorm(.975)*sqrt(sum(se^2))
  .(studies=.N,Q=q,df=.N-1,p=pchisq(q,.N-1,lower.tail=FALSE),ratio=exp(b),lower=exp(b-width),upper=exp(b+width))
},by=.(sample,grade,adjustment,model,term)]
stopifnot(all(between[sample=="All"]$studies==3L),all(between[sample=="Paired"]$studies==2L))
write_tab(between,"between_studies")
# Patients, not events, are omitted. This also removes their earlier contributions as comparators.
assess <- function(i,g,patients){
  a <- patients[-i]
  a[,partition:=get(stratum(g))]
  b <- function(fm)coef(coxph(fm,data=a,ties="efron"))
  solo <- c(b(Surv(t2,r2)~replication+strata(partition)),b(Surv(t2,r2)~mitotic+strata(partition)))
  joint <- b(Surv(t2,r2)~replication+mitotic+strata(partition))
  data.table(grade=g,term=names(solo),delta=joint-solo,alone=exp(solo),joint=exp(joint),lower_after=joint<solo)
}
prev <- options(warn=2)
influence <- rbindlist(lapply(grades,function(g){
  groups <- sets(pair,TRUE)[c("Pooled","Boston","TRACERx")]
  rbindlist(lapply(groups,function(d)rbindlist(lapply(seq_len(nrow(d)),assess,g=g,patients=d))),idcol="population")
}))
options(prev)
stopifnot(all(is.finite(influence$joint)),nrow(influence)==1776)
influence <- influence[,.(iterations=.N,min_alone=min(alone),max_alone=max(alone),
                 min_joint=min(joint),max_joint=max(joint),lower_after=sum(lower_after),
                 min_change=min(delta),max_change=max(delta)),by=.(population,grade,term)]
write_tab(influence,"patient_influence")
