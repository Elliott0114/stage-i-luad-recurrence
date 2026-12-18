source("lib/cohorts.R")
source("lib/primary.R")
source("lib/time.R")
f[,point_repl:=replication*(points-mean(points))]
f[,specific_grade:=interaction(cohort,stage,g3,stas,vpi,lvi,drop=TRUE)]
primary <- rbind_all(list(
    fitrow(f,"substage",adj="stage"),fitrow(f,"main"),fitrow(f,"main",period="0-5"),
    fitrow(f,"components",adj=c("stage","high","stas","lvi","vpi")),
    fitrow(f,"clinical",adj=c(covs,"age10","sex","size_cm")),
    fitrow(f,"immune_stroma",adj=c(covs,"immune","stroma")),
    fitrow(f,"point_interaction",v=c("replication","point_repl"),terms="point_repl"),
    fitrow(f,"exact_grade_1_2_3",adj=NULL,strat="specific_grade"),
    fitrow(allpath[is.finite(mitoses)&rna==0],"count_no_rna",v="mitotic")))
write_tab(primary,"clinical")
write_tab(time_effect(f,"replication",covs,"stage+points","clinical"),"time_contrast")
more <- list()
for(k in c("BD","BV","NYU","TX","Boston")){
  sel <- if(k=="Boston") f$study=="Boston" else f$cohort==k
  more[[k]] <- rbind_all(list(fitrow(f[!sel],"omit",pop=k),fitrow(f[sel],"main",pop=k)))
}
write_tab(rbind_all(more),"series")
groups <- list(Intermediate=f[points %in% 1:2],High=f[points>=3],IA=f[stage=="IA"],IB=f[stage=="IB"],
               Grade_3=f[high==1],Grade_1_2=f[high==0])
sub <- rbind_all(lapply(names(groups),function(k)
  fitrow(groups[[k]],"stage_strata",pop=k,adj="points",strat="stagestratum")))
write_tab(sub,"subgroups")
paired <- f[is.finite(mitotic)]
mph <- coxph(Surv(t2,r2)~replication+stage+points+strata(cohort),data=f,x=TRUE)
diag <- as.data.table(cox.zph(mph)$table,keep.rownames="term")
write_tab(diag,"proportionality")
primary_coef <- rbind_all(lapply(c("0-2","0-5"),function(t) rbind_all(list(
   fitrow(f,"primary",period=t,terms=NULL),
   fitrow(paired,"paired_RNA",pop="paired_mitosis",period=t,terms=NULL),
   fitrow(paired,"paired_count",pop="paired_mitosis",period=t,v="mitotic",terms=NULL),
   fitrow(paired,"paired_both",pop="paired_mitosis",period=t,v=c("replication","mitotic"),terms=NULL)))))
stopifnot(all(primary_coef$warning==""),all(is.finite(primary_coef$se)),nrow(primary_coef)==28)
write_tab(primary_coef,"published_models")
# TRACERx times start at registration. Vary that series' cutoff only, leaving event dates intact.
time_origin <- rbind_all(lapply(c(-30,0,30),function(offset){
  y <- copy(f)
  y[cohort=="TX",c("t2","r2"):=.(pmin(t5,early+offset),as.integer(rec==1 & t5<=early+offset))]
  p <- y[is.finite(mitotic)]
  out <- rbind_all(lapply(c("cohort","exactstratum"),function(stratum){
    adjust <- if(stratum=="cohort") covs else NULL
    rbind_all(list(fitrow(y,stratum,adj=adjust,strat=stratum),
         fitrow(p,stratum,adj=adjust,pop="paired_mitosis",v=c("replication","mitotic"),strat=stratum)))
  }))
  out[,TX_days:=early+offset]
  out
}))
stopifnot(all(time_origin$warning==""),nrow(time_origin)==18L)
write_tab(time_origin,"time_origin")
extra <- rbind_all(lapply(unique(ext$cohort),function(k){
  a <- ext[cohort==k]
  rbind_all(lapply(markers,function(j)rbind_all(lapply(c("0-2","0-5"),function(t)
     fitrow(a,"stage",v=j,adj="stage",pop=k,period=t)))))
}))
write_tab(extra,"external")
stopifnot(!any(nzchar(extra$warning)),all(extra[,.N,by=.(window,term)]$N==4))
meta <- rbind_all(lapply(split(extra,by=c("window","term")),function(q)pool(q,"all_arrays")))
omit <- rbind_all(lapply(unique(ext$cohort),function(k)
  pool(extra[term=="replication" & window=="0-2" & population!=k],paste0("omit_",k))))
write_tab(rbind(meta,omit),"external_summary")
ref <- fread(file.path(lo,"reference_scale.tsv"))
jp <- merge(ext[cohort=="GSE31210"],ref,by="id")
stopifnot(nrow(jp)==162L,cor(jp$replication,jp$japan_reference)>0.999999)
write_tab(fitrow(jp,"Reference SD",v="japan_reference",adj="stage",pop="GSE31210"),"japan_reference")
# Death and relapse occur on their own dates, including death after the last recurrence assessment.
comp <- copy(ext)
comp[,t2:=pmin(early,fifelse(dead==1L,fifelse(event==1L,pmin(days,os),os),days))]
comp[,r2:=as.integer(r2==1L | (dead==1L & os<=early))]
stopifnot(!anyNA(comp[,.(r2,t2)]),all(comp$t2>0))
combined <- rbind_all(lapply(unique(comp$cohort),function(k)
    fitrow(comp[cohort==k],"Relapse or death",adj="stage",pop=k)))
stopifnot(all(combined$warning==""),nrow(combined)==4L)
write_tab(combined,"array_composite")
write_tab(pool(combined,"Relapse or death"),"composite_summary")
write_tab(f[,.(n=.N,high_grade=sum(high),STAS=sum(stas),IB=sum(stage=="IB")),by=rep_hi],"rna_groups")
save_work(f,"plot_frame")
write_tab(merge(read_data("screening"),f[,.(included=.N,two_year=sum(r2)),by=cohort],by="cohort"),"eligibility")
write_tab(merge(read_data("arrays_screening"),ext[,.(analysed=.N,early=sum(r2)),by=cohort],by="cohort",sort=FALSE),"array_flow")
write_tab(f[,.(age_under60=sum(age10<6),age_60_69=sum(age10==6),age_70plus=sum(age10>=7)),by=cohort],"age_groups")
