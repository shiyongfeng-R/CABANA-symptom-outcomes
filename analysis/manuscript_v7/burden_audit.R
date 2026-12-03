source("manuscript_v5/prepare_v5.R")
m<-mdata
mc<-read("medicomp")
q<-merge(mc[which(mc$EGTEST=="Holter"&mc$RECORD_STATUS=="Current"&mc$EGDAT>=335&mc$EGDAT<=394&mc$RECORDING_DUR>=20*3600&mc$RECORDING_DUR<=86400),],m[,c("DEIDNUM","PEXDT")],by="DEIDNUM")
q<-q[abs(q$EGDAT-q$PEXDT)<=30,]
cat("Holter candidate rows",nrow(q),"participants",length(unique(q$DEIDNUM)),"events",sum(m$event[m$DEIDNUM%in%q$DEIDNUM]),"\n")
for(n in c("AFIB_COUNT","AFIB_TOTAL_EPS_DUR","AFIB_PERCENT_DUR_BURD","AFLUT_COUNT","AFIB_AFLUT_COUNT","AFIB_AFLUT_TOTAL_EPS_DUR","AFIB_AFLUT_PERCENT_DUR_BURD","HOLTER_DATASET_CHUNK_CT","HOLTER_DATASET_CHUNK_IDX","RECORDING_SHUT_DUR")) {z<-q[[n]]; cat(n, "missing",sum(is.na(z)),"\n");print(summary(z))}
cat("AF count vs duration availability\n");print(table(count=ifelse(is.na(q$AFIB_COUNT),"missing",ifelse(q$AFIB_COUNT==0,"zero","positive")),duration=ifelse(is.na(q$AFIB_TOTAL_EPS_DUR),"missing",ifelse(q$AFIB_TOTAL_EPS_DUR==0,"zero","positive"))))
cat("AF+flutter count vs combined duration availability\n");print(table(count=ifelse(is.na(q$AFIB_AFLUT_COUNT),"missing",ifelse(q$AFIB_AFLUT_COUNT==0,"zero","positive")),duration=ifelse(is.na(q$AFIB_AFLUT_TOTAL_EPS_DUR),"missing",ifelse(q$AFIB_AFLUT_TOTAL_EPS_DUR==0,"zero","positive"))))
cat("duplicate matched days",sum(duplicated(q[,c("DEIDNUM","EGDAT")])),"\n")
cat("duplicate patient+transmission current",sum(duplicated(q[,c("DEIDNUM","TRMSRNUM")])),"\n")
cat("maximum recording duration discrepancy", max(abs(q$AFIB_PERCENT_DUR_BURD -100*q$AFIB_TOTAL_EPS_DUR/q$RECORDING_DUR),na.rm=TRUE),"\n")
