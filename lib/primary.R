# Use the same binary high-grade definition across series in the main analyses.
# profiles.R, paired_changes.R and concordance.R keep both definitions, labelled.
for (d in list(f,allpath)) {
  d[, `:=`(high=hg20,points=points20)]
  d[,risk:=factor(fcase(points==0,"Low",points<=2,"Intermediate",default="High"),
                   levels=c("Low","Intermediate","High"))]
  d[,combo:=paste(high,stas,vpi,lvi,sep="")]
  d[,exactstratum:=interaction(cohort,combo,stage,drop=TRUE)]
}
rm(d)
