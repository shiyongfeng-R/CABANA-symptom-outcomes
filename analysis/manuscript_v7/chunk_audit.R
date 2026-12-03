source('manuscript_v5/prepare_v5.R')
m<-mdata;mc<-read('medicomp')
q<-merge(mc[which(mc$EGTEST=="Holter"&mc$RECORD_STATUS=="Current"&mc$EGDAT>=335&mc$EGDAT<=394&mc$RECORDING_DUR>0&mc$RECORDING_DUR<=86400),],m[,c('DEIDNUM','PEXDT')],by='DEIDNUM');q<-q[abs(q$EGDAT-q$PEXDT)<=30,]
# data group uses current records only, no missing burden imputation
sp<-split(q,interaction(q$DEIDNUM,q$TRMSRNUM,drop=TRUE))
z<-do.call(rbind,lapply(sp,function(g){data.frame(n=nrow(g),expected=unique(g$HOLTER_DATASET_CHUNK_CT)[1],nunique=length(unique(g$HOLTER_DATASET_CHUNK_IDX)),same_expected=length(unique(g$HOLTER_DATASET_CHUNK_CT))==1,complete=length(unique(g$HOLTER_DATASET_CHUNK_CT))==1&&setequal(g$HOLTER_DATASET_CHUNK_IDX,seq_len(g$HOLTER_DATASET_CHUNK_CT[1]))&&nrow(g)==g$HOLTER_DATASET_CHUNK_CT[1],positive=sum(!is.na(g$AFIB_PERCENT_DUR_BURD)),id=g$DEIDNUM[1],minday=min(g$EGDAT),maxday=max(g$EGDAT),shut=sum(g$RECORDING_SHUT_DUR,na.rm=TRUE),dur=sum(g$RECORDING_DUR,na.rm=TRUE))}))
cat("Window Holter transmissions",nrow(z),"participants",length(unique(z$id)),"complete",sum(z$complete), "complete participants",length(unique(z$id[z$complete])),"complete events",sum(m$event[m$DEIDNUM%in%z$id[z$complete]]),"\n")
print(table(complete=z$complete,AF_field=ifelse(z$positive==0,"none reported",ifelse(z$positive==z$n,"all reported","partial reported"))))
cat("All explicitly reported values in complete transmissions participants",length(unique(z$id[z$complete&z$positive==z$n])),"\n")
cat("Recording duration sum hours complete summary\n");print(summary(z$dur[z$complete]/3600))
cat("Shutdown fraction complete summary\n");print(summary(z$shut[z$complete]/z$dur[z$complete]))
cat("Fraction reported AF percentage vs raw/recording, versus raw/(recording-shutdown)\n")
r<-q[!is.na(q$AFIB_PERCENT_DUR_BURD)&q$RECORDING_DUR>q$RECORDING_SHUT_DUR,];print(summary(abs(r$AFIB_PERCENT_DUR_BURD-100*r$AFIB_TOTAL_EPS_DUR/r$RECORDING_DUR)));print(summary(abs(r$AFIB_PERCENT_DUR_BURD-100*r$AFIB_TOTAL_EPS_DUR/(r$RECORDING_DUR-r$RECORDING_SHUT_DUR))))
# Prespecified as a detection-report sensitivity, not AF burden; no missing-to-zero imputation.
z<-z[z$complete&z$dur>=72*3600&z$dur<=96*3600,]
stopifnot(!anyDuplicated(z$id))
m$current5<-m$follow/5
y<-m[m$DEIDNUM%in%z$id,];y$reported<-as.integer(z$positive[match(y$DEIDNUM,z$id)]>0);y$hours<-z$dur[match(y$DEIDNUM,z$id)]/3600
cat("72-96 hour complete transmission subset ",nrow(y), "events",sum(y$event),"\n")
print(aggregate(cbind(n=rep(1,nrow(y)),events=y$event)~reported,y,sum))
f<-Surv(time,event)~AGE+arm+af_type+htn+dm+hf+stroke+rhythm+current5+strata(gender)
ff<-lapply(list(f,update(f,.~.+reported+hours)),coxph,data=y)
rr<-do.call(rbind,lapply(seq_along(ff),function(i){k<-ff[[i]];cc<-summary(k)$conf.int['current5',];data.frame(model=c('Matched spot ECG','Additional indicator of positive AF duration reported and recording hours')[i],N=k$n,events=k$nevent,HR=cc[1],lower=cc[3],upper=cc[4],row.names=NULL)}))
write.csv(rr,'manuscript_v7/monitoring_detection.csv',row.names=FALSE);print(rr)
fsmall<-Surv(time,event)~AGE+arm+rhythm+current5+strata(gender)
ff<-lapply(list(fsmall,update(fsmall,.~.+reported+hours)),coxph,data=y)
rs<-do.call(rbind,lapply(seq_along(ff),function(i){k<-ff[[i]];cc<-summary(k)$conf.int['current5',];data.frame(model=c('Reduced matched spot ECG','Reduced plus positive AF report indicator and recording hours')[i],N=k$n,events=k$nevent,HR=cc[1],lower=cc[3],upper=cc[4],row.names=NULL)}))
write.csv(rbind(rr,rs),'manuscript_v7/monitoring_detection.csv',row.names=FALSE);print(rs)
