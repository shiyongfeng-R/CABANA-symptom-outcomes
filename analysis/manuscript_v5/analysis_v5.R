source("manuscript_v5/prepare_v5.R")
o<-"manuscript_v5"
m<-mdata;m$current5<-m$follow/5;m$baseline5<-m$base/5
f<-Surv(time,event)~AGE+arm+af_type+htn+dm+hf+stroke+rhythm+strata(gender)
fit<-function(dat,formula=update(f,.~.+current5),term="current5",label="") {
  ff<-coxph(formula,dat,x=TRUE,y=TRUE); s<-summary(ff); c<-s$conf.int[term,]; data.frame(analysis=label,N=ff$n,events=ff$nevent,HR=c[1],lower=c[3],upper=c[4],p=s$coefficients[term,5],row.names=NULL)
}
a0<-coxph(f,m);a1<-coxph(update(f,.~.+baseline5),m);a2<-coxph(update(f,.~.+current5),m);a3<-coxph(update(f,.~.+baseline5+current5),m)
res<-rbind(fit(m,update(f,.~.+baseline5),"baseline5","Baseline only"),fit(m,label="Current only"),fit(m,update(f,.~.+baseline5+current5),"current5","Both: current"),fit(m,update(f,.~.+baseline5+current5),"baseline5","Both: baseline"))
write.csv(res,file.path(o,"model_comparison.csv"),row.names=FALSE)
print(res);print(anova(a0,a1));print(anova(a0,a2));print(anova(a2,a3))
# Primary event cause; same-day discordant causes labelled unknown/mixed, death takes precedence.
hcause<-lapply(split(hh,hh$DEIDNUM),function(v){v<-v[v$HSPADMDT==min(v$HSPADMDT),]; c<-unique(ifelse(v$HSPCARDO%in%1,"Arrhythmic",ifelse(v$HSPCARDO%in%2:7,"Nonarrhythmic","Unknown"))); if(length(c)==1)c else "Unknown"})
m$cause<-ifelse(m$event==0,"Censored",ifelse(!is.na(m$DTHDT)&m$DTHDT==m$eventday,"Death",unlist(hcause)[match(m$DEIDNUM,names(hcause))]))
stopifnot(!anyNA(m$cause)); print(table(m$cause))
rows<-list()
for(k in c("Arrhythmic","Nonarrhythmic","Death","Unknown")){
 q<-m;q$event<-as.integer(q$cause==k)
 if(sum(q$event)>=30) rows[[k]]<-fit(q,label=paste("First event:",k))
 else rows[[k]]<-data.frame(analysis=paste("First event:",k),N=nrow(q),events=sum(q$event),HR=NA,lower=NA,upper=NA,p=NA)
}
# Death/nonarrhythmic CV hospitalization; ascertainment extends to any documented later qualifying/CV event.
nh<-hh[hh$HSPCARDO%in%2:7,]; nd<-aggregate(HSPADMDT~DEIDNUM,nh,min)
q<-m;q$nonarr<-nd$HSPADMDT[match(q$DEIDNUM,nd$DEIDNUM)]
q$end<-pmin(ifelse(is.na(q$DTHDT),Inf,q$DTHDT),ifelse(is.na(q$nonarr),Inf,q$nonarr))
latest<-aggregate(HSPADMDT~DEIDNUM,hh,max)
q$obs<-pmax(q$STVISDT,latest$HSPADMDT[match(q$DEIDNUM,latest$DEIDNUM)],q$DTHDT,na.rm=TRUE)
q$event<-as.integer(is.finite(q$end)&q$end<=q$obs)
q$time<-pmin(q$end,q$obs)-395; stopifnot(all(q$time>0))
rows[["deathnon"]]<-fit(q,label="Death or nonarrhythmic admission (allows earlier arrhythmic admission)")
write.csv(do.call(rbind,rows),file.path(o,"endpoint_subtypes.csv"),row.names=FALSE)
print(do.call(rbind,rows))
# Matched ECG metadata, preserve original selection.
e0<-merge(ec[ec$ECGDT%in%335:395&ec$ECGPRHYM%in%c(1,2,3,5),],m[,c("DEIDNUM","PEXDT")],by="DEIDNUM")
e0<-e0[abs(e0$ECGDT-e0$PEXDT)<=30,];e0$gap<-abs(e0$ECGDT-e0$PEXDT)
e0<-e0[order(e0$DEIDNUM,e0$gap,e0$ECGDT),]
ties<-lapply(split(e0,e0$DEIDNUM),function(v){v<-v[v$gap==min(v$gap)&v$ECGDT==min(v$ECGDT[v$gap==min(v$gap)]),]; r<-unique(v$ECGHRATE[v$ECGHRATE%in%20:250]); data.frame(DEIDNUM=v$DEIDNUM[1],ECGDT=v$ECGDT[1],rate=if(length(r)==1)r else NA_real_,planned=all(v$ECGVIS%in%4))})
meta<-do.call(rbind,ties);m<-merge(m,meta,by="DEIDNUM",all.x=TRUE);m$gap<-m$ECGDT-m$PEXDT
m$rate10<-m$rate/10
m$nyha<-factor(ifelse(a$NYHCLASS[match(m$DEIDNUM,a$DEIDNUM)]%in%0,"No CHF",ifelse(a$NYHCLASS[match(m$DEIDNUM,a$DEIDNUM)]%in%1,"I",ifelse(a$NYHCLASS[match(m$DEIDNUM,a$DEIDNUM)]%in%2:4,"II-IV",NA))))
md<-read("mdh");m$cad<-md$MDH05[match(m$DEIDNUM,md$DEIDNUM)]
prev<-h[which(h$HSPADMDT>=0 & h$HSPADMDT<=395 & h$HSPREAS==1 & h$HSPCARDO==2 & h$HSPTYPE==2),];m$priorhf<-as.integer(m$DEIDNUM%in%prev$DEIDNUM)
timing<-data.frame(metric=c("Symptom day median","Symptom day Q1","Symptom day Q3","ECG signed gap median","ECG signed gap Q1","ECG signed gap Q3","Before","Same day","After","ECG to landmark median","ECG rate available","NYHA available","CAD available","Prior HF admission","Scheduled month12 ECG"),value=c(quantile(m$PEXDT,c(.5,.25,.75)),quantile(m$gap,c(.5,.25,.75)),sum(m$gap<0),sum(m$gap==0),sum(m$gap>0),median(395-m$ECGDT),sum(!is.na(m$rate)),sum(!is.na(m$nyha)),sum(!is.na(m$cad)),sum(m$priorhf),sum(m$planned)))
write.csv(timing,file.path(o,"timing.csv"),row.names=FALSE); print(timing)
s<-list(fit(m,label="Main"))
for(k in c(30,90)){q<-m[m$time>k,];q$time<-q$time-k;s[[length(s)+1]]<-fit(q,label=paste("Delayed landmark",k,"days"))}
s[[length(s)+1]]<-fit(m[m$gap==0,],label="Same-day ECG")
s[[length(s)+1]]<-fit(m[m$planned,],label="Scheduled month-12 ECG")
for(k in c("rate10","nyha","cad","priorhf")){
 q<-m[!is.na(m[[k]]),];s[[length(s)+1]]<-fit(q,label=paste("Matched subset:",k));s[[length(s)+1]]<-fit(q,update(f,as.formula(paste(".~.+current5+",k))),label=paste("Adjusted:",k))
}
for(k in levels(m$rhythm)){q<-m[m$rhythm==k,];s[[length(s)+1]]<-fit(q,update(f,.~.-rhythm+current5),label=paste("Within rhythm:",k))}
i<-coxph(update(f,.~.+current5*rhythm),m);print(anova(a2,i))
ss<-do.call(rbind,s);print(ss);write.csv(ss,file.path(o,"sensitivity_current.csv"),row.names=FALSE)
# Four group adjusted associations and standardization in baseline >=2.
q<-m[m$base>=2,];q$g<-droplevels(q$g); fg<-Surv(time,event)~AGE+arm+base+af_type+htn+dm+hf+stroke+g+strata(gender)
gfit<-coxph(fg,q,x=TRUE,y=TRUE); print(summary(gfit)$conf.int[grep("^g",rownames(summary(gfit)$conf.int)),])
calc<-function(q){gfit<-coxph(fg,q,x=TRUE,y=TRUE);sapply(levels(q$g),function(k){n<-q;n$g<-factor(k,levels=levels(q$g));mean(riskRegression::predictRisk(gfit,newdata=n,times=730))})}
gpoint<-calc(q); set.seed(20261126);bb<-replicate(500,{ii<-unlist(lapply(split(seq_len(nrow(q)),q$gender),function(i)sample(i,length(i),replace=TRUE))); tryCatch(calc(q[ii,]),error=function(e)rep(NA_real_,4))})
ci<-t(apply(bb,1,quantile,c(.025,.975),na.rm=TRUE));s<-summary(gfit);hh2<-s$conf.int[grep("^g",rownames(s$conf.int)),]; gr<-data.frame(group=levels(q$g),N=as.integer(table(q$g)),events=as.integer(tapply(q$event,q$g,sum)),HR=c(1,hh2[,1]),lower=c(NA,hh2[,3]),upper=c(NA,hh2[,4]),risk=gpoint,risk_lower=ci[,1],risk_upper=ci[,2],bootstrap_success=rowSums(is.finite(bb)));write.csv(gr,file.path(o,"phenotypes.csv"),row.names=FALSE);print(gr)
