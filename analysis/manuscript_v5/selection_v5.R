source("manuscript_v5/prepare_v5.R")
o<-"manuscript_v5"
# Target: alive and followup observable, no extrapolation to pre-landmark deaths.
q<-x[(is.na(x$DTHDT)|x$DTHDT>395)&!is.na(x$last)&x$last>395,]
q<-merge(q,bi[,c("DEIDNUM","af_type")],by="DEIDNUM",all.x=TRUE);q<-merge(q,mh[,c("DEIDNUM","htn","dm","hf","stroke")],by="DEIDNUM",all.x=TRUE)
q$gender<-factor(q$GENDER);q$arm<-factor(ifelse(q$RNDARM==1,"Ablation","Drug therapy"))
bl<-read("assessbl"); md<-read("mdh");q$cad<-md$MDH05[match(q$DEIDNUM,md$DEIDNUM)];q$nyha<-factor(ifelse(bl$BNYHCLAS[match(q$DEIDNUM,bl$DEIDNUM)]%in%0,"0",ifelse(bl$BNYHCLAS[match(q$DEIDNUM,bl$DEIDNUM)]%in%1,"I",ifelse(bl$BNYHCLAS[match(q$DEIDNUM,bl$DEIDNUM)]%in%2:4,"II-IV","Unknown"))))
q$wh<-factor(ifelse(bl$RACEWHIT[match(q$DEIDNUM,bl$DEIDNUM)]%in%1,"White checkbox","Other/unknown"))
q$sel<-as.integer(q$DEIDNUM%in%mdata$DEIDNUM);q$event<-is.finite(q$eventday)&q$eventday<=q$last
q$time<-pmin(q$eventday,q$last)-395
q$missing_stage<-ifelse(is.na(q$base),"Baseline missing",ifelse(is.na(q$follow),"12-month score/window missing",ifelse(is.na(q$ECGPRHYM),"ECG missing","Included")))
print(aggregate(cbind(N=rep(1,nrow(q)),events=q$event)~missing_stage,q,sum))
write.csv(aggregate(cbind(N=rep(1,nrow(q)),events=q$event)~missing_stage,q,sum),file.path(o,"selection_stages.csv"),row.names=FALSE)
q$prior<-as.integer(q$DEIDNUM%in%h$DEIDNUM[which(h$HSPADMDT>=0&h$HSPADMDT<=395&h$HSPTYPE==2&h$HSPREAS==1)])
q<-q[complete.cases(q[,c("AGE","gender","arm","af_type","htn","dm","hf","stroke","cad","nyha","wh","prior")]),]
g<-glm(sel~AGE+gender+arm+af_type+htn+dm+hf+stroke+cad+nyha+wh+prior,family=binomial,data=q);q$ps<-predict(g,type="response")
q$w<-mean(q$sel)/q$ps; a<-quantile(q$w[q$sel==1],c(.01,.99));q$wt<-pmin(pmax(q$w,a[1]),a[2])
m<-merge(mdata,q[q$sel==1,c("DEIDNUM","wt")],by="DEIDNUM"); m$current5<-m$follow/5
f<-coxph(Surv(time,event)~AGE+arm+af_type+htn+dm+hf+stroke+rhythm+current5+strata(gender),data=m,weights=wt,robust=TRUE);s<-summary(f)$conf.int["current5",]
result<-data.frame(target_N=nrow(q),N=nrow(m),events=sum(m$event),ESS=sum(m$wt)^2/sum(m$wt^2),HR=s[1],lower=s[3],upper=s[4]);print(result);write.csv(result,file.path(o,"selection_current.csv"),row.names=FALSE)
# Aggregate ascertainment for current LVEF
te<-read("tte");te<-te[which(te$TTECHDT>=335&te$TTECHDT<=395&te$TTECHEF%in%1:100),];te<-merge(te,mdata[,c("DEIDNUM","PEXDT")],by="DEIDNUM");te<-te[abs(te$TTECHDT-te$PEXDT)<=30,];te<-te[order(te$DEIDNUM,abs(te$TTECHDT-te$PEXDT),te$TTECHDT),];te<-te[!duplicated(te$DEIDNUM),];cat("Contemporary TTE LVEF:",nrow(te),"events",sum(mdata$event[mdata$DEIDNUM%in%te$DEIDNUM]),"\n")
# Distribution primary cause of first hospitalization among first admission cases, excluding death ties
w<-merge(hh,mdata[,c("DEIDNUM","eventday","DTHDT")],by="DEIDNUM");w<-w[which(w$HSPADMDT==w$eventday&(is.na(w$DTHDT)|w$DTHDT>w$eventday)),];w<-w[!duplicated(w[,c("DEIDNUM","HSPCARDO")]),];print(table(w$HSPCARDO,useNA="always"))
