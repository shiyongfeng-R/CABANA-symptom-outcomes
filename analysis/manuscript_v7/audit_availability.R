source("manuscript_v5/prepare_v5.R")
m<-mdata
mc<-read("medicomp")
for(n in c("EGDAT","EGTEST","EGMETHOD","RECORD_STATUS","PROBLEM","CRITICAL_PROBLEM_REC","CORR_REC_FL","RECORDING_DUR","AFIB_PERCENT_DUR_BURD","AFIB_AFLUT_PERCENT_DUR_BURD","HOLTER_DATASET_CHUNK_CT","VISIT")){
 z<-mc[[n]];cat(n,"class",class(z),"missing",sum(is.na(z)),"\n");if(length(unique(z))<40)print(table(z,useNA='always')) else if(is.numeric(z))print(summary(z))
}
cat("matched participants",sum(m$DEIDNUM%in%mc$DEIDNUM),"\n")
lab<-read("lab");print(table(lab$LBCREVL_UNIT,useNA='always'));print(summary(lab$LBCREVL_NORM));print(summary(lab$LBCREDT))
eq<-read("eq5d");print(table(eq$EQ5DVIS,useNA='always'));print(summary(eq$EQ5DDT))
ml<-read("medlog");print(table(ml$VISIT,useNA='always'));print(table(ml$FUMED,useNA='always'))
