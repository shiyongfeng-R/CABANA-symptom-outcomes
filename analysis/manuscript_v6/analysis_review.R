source("manuscript_v5/prepare_v5.R")
o<-"manuscript_v6"
m<-mdata; m$current5<-m$follow/5
f0<-Surv(time,event)~AGE+arm+af_type+htn+dm+hf+stroke+strata(gender)
f<-update(f0,.~.+rhythm+current5)
stopifnot(nrow(m)==785,sum(m$event)==165)
fitrow<-function(q,ff=f,term="current5",label="") {
 k<-coxph(ff,q,x=TRUE,y=TRUE);ss<-summary(k);ci<-ss$conf.int[term,];data.frame(analysis=label,N=k$n,events=k$nevent,HR=ci[1],lower=ci[3],upper=ci[4],p=ss$coefficients[term,5],row.names=NULL)
}
main<-fitrow(m,label="Reference")
bl<-read("assessbl"); md<-read("mdh")
idx<-match(m$DEIDNUM,bl$DEIDNUM); j<-match(m$DEIDNUM,b$DEIDNUM); k<-match(m$DEIDNUM,md$DEIDNUM); ia<-match(m$DEIDNUM,a$DEIDNUM)
m$priorAF<-ifelse(b$ARHAF[j]%in%0:1,b$ARHAF[j],NA)
m$BMI<-bl$BWEIGHT[idx]/(bl$BHEIGHT[idx]/100)^2;m$BMI[!is.finite(m$BMI)|m$BMI<10|m$BMI>80]<-NA
m$apnoea<-ifelse(md$MDH16[k]%in%0:1,md$MDH16[k],NA)
m$CCS<-ifelse(a$CCSCLAS[ia]%in%0:4,a$CCSCLAS[ia],NA)
pre<-h[which(h$HSPADMDT>=0 & h$HSPADMDT<=395 & h$HSPTYPE==2 & h$HSPREAS==1),]
m$priorCV<-as.integer(m$DEIDNUM%in%pre$DEIDNUM)
abl<-read("pviabl1");cv<-read("cversion")
m$receivedAbl<-as.integer(m$DEIDNUM%in%abl$DEIDNUM[which(abl$ABLATDT>=0&abl$ABLATDT<=395)])
rows<-list(main)
for(v in c("priorAF","priorCV","BMI","apnoea","CCS","receivedAbl")){
 q<-m[!is.na(m[[v]]),];rows<-c(rows,list(fitrow(q,label=paste("Matched",v)),fitrow(q,update(f,as.formula(paste(".~.+",v))),label=paste("Adjusted",v))))
}
vs<-c("priorAF","priorCV","BMI","apnoea","CCS","receivedAbl")
q<-m[complete.cases(m[,vs]),];rows<-c(rows,list(fitrow(q,label="Matched expanded"),fitrow(q,update(f,.~.+priorAF+priorCV+BMI+apnoea+CCS+receivedAbl),label="Expanded all")))
# event-independent status/assessment horizon, same cohort wherever eligible
q<-m[!is.na(m$STVISDT)&m$STVISDT>395,]; q$event<-as.integer(q$event==1&q$eventday<=q$STVISDT);q$time<-pmin(q$STVISDT,q$eventday)-395
rows<-c(rows,list(fitrow(q,label="Contact-only censoring")))
# Exclude all qualifying hospitalizations with primary/secondary cardioversion or linked ablation date during admission.
# This is intentionally conservative; not every linked procedure is elective.
u<-hh
proc<-u$HSPCARDO%in%1 & u$HSPCARR%in%3 | u$HSPSACDV%in%1
link<-function(p,day){v<-merge(data.frame(i=seq_len(nrow(u)),DEIDNUM=u$DEIDNUM,ad=u$HSPADMDT,dis=u$HSPDSCDT),p[,c("DEIDNUM",day)],by="DEIDNUM");v$end<-ifelse(is.na(v$dis)|v$dis<v$ad,v$ad,v$dis);unique(v$i[which(v[[day]]>=v$ad&v[[day]]<=v$end)])}
proc[link(abl,"ABLATDT")]<-TRUE;proc[link(cv,"CVERDT")]<-TRUE
v<-u[!proc,]; first<-tapply(v$HSPADMDT,v$DEIDNUM,min)
q<-m; q$end<-pmin(ifelse(is.na(q$DTHDT),Inf,q$DTHDT),ifelse(is.na(first[as.character(q$DEIDNUM)]),Inf,first[as.character(q$DEIDNUM)]))
# contact-only horizon for comparability
q<-q[!is.na(q$STVISDT)&q$STVISDT>395,];q$event<-as.integer(q$end<=q$STVISDT);q$time<-pmin(q$end,q$STVISDT)-395
rows<-c(rows,list(fitrow(q,label="Contact-only, excluding procedure-associated admissions")))
# For subgroup, avoid overfit.
for(rh in levels(m$rhythm)){q<-m[m$rhythm==rh,];rows<-c(rows,list(fitrow(q,Surv(time,event)~AGE+arm+current5+strata(gender),label=paste("Reduced subgroup",rh))))}
write.csv(do.call(rbind,rows),file.path(o,"review_sensitivity.csv"),row.names=FALSE)
# all models same cohort, nested LR vs clinical only
fs<-list(Clinical=f0,Rhythm=update(f0,.~.+rhythm),Symptoms=update(f0,.~.+current5),Both=f)
mods<-lapply(fs,coxph,data=m,x=TRUE,y=TRUE)
modtab<-do.call(rbind,lapply(names(mods),function(n){k<-mods[[n]];s<-summary(k);data.frame(model=n,N=k$n,events=k$nevent,loglik=k$loglik[2],C=s$concordance[1],LR_vs_clinical=2*(k$loglik[2]-mods[[1]]$loglik[2]),df=length(coef(k))-length(coef(mods[[1]])))}))
modtab$p<-ifelse(modtab$df>0,pchisq(modtab$LR_vs_clinical,modtab$df,lower.tail=FALSE),NA)
write.csv(modtab,file.path(o,"nested_models.csv"),row.names=FALSE)
write.csv(rbind(fitrow(m,fs$Rhythm,"rhythmSR","Rhythm only: SR vs AF/AFL/AT"),fitrow(m,f,"rhythmSR","Joint: SR vs AF/AFL/AT"),fitrow(m,fs$Symptoms,"current5","Symptoms only"),main),file.path(o,"model_terms.csv"),row.names=FALSE)
int<-coxph(update(f,.~.+arm:current5),m)
write.csv(data.frame(arm_interaction_p=pchisq(2*(int$loglik[2]-mods$Both$loglik[2]),1,lower.tail=FALSE),rhythm_added_p=pchisq(2*(mods$Both$loglik[2]-mods$Symptoms$loglik[2]),1,lower.tail=FALSE),symptom_added_p=pchisq(2*(mods$Both$loglik[2]-mods$Rhythm$loglik[2]),1,lower.tail=FALSE),reverse_KM=summary(survfit(Surv(time,1-event)~1,m))$table["median"],after_contact=sum(m$event==1&m$eventday>m$STVISDT,na.rm=TRUE),proc_total=sum(proc),proc_people=sum(m$DEIDNUM%in%u$DEIDNUM[proc])),file.path(o,"audit_metrics.csv"),row.names=FALSE)
brk<-quantile(m$follow,c(1/3,2/3));m$tertile<-cut(m$follow,c(-Inf,brk,Inf),include.lowest=TRUE)
risk<-summary(survfit(Surv(time,event)~tertile,m),times=730)
write.csv(data.frame(group=levels(m$tertile),N=as.integer(table(m$tertile)),events=as.integer(tapply(m$event,m$tertile,sum)),risk=1-risk$surv,lower=1-risk$upper,upper=1-risk$lower),file.path(o,"tertiles.csv"),row.names=FALSE)
# item labels verified from CRF: AFSYM01 palpitations, 06 shortness of breath, 08 fatigue.
m$palp<-a$AFSYM01[ia]-1;m$dysp<-a$AFSYM06[ia]-1;m$fatigue<-a$AFSYM08[ia]-1
hcause<-lapply(split(hh,hh$DEIDNUM),function(v){v<-v[v$HSPADMDT==min(v$HSPADMDT),];c<-unique(ifelse(v$HSPCARDO%in%1,"Arrhythmic",ifelse(v$HSPCARDO%in%2:7,"Nonarrhythmic","Unknown")));if(length(c)==1)c else "Unknown"})
m$cause<-ifelse(m$event==0,"Censored",ifelse(!is.na(m$DTHDT)&m$DTHDT==m$eventday,"Death",unlist(hcause)[match(m$DEIDNUM,names(hcause))]))
ir<-list()
for(cause in c("Composite","Arrhythmic","Nonarrhythmic")){
 q<-m;if(cause!="Composite")q$event<-as.integer(q$cause==cause)
 for(v in c("palp","dysp","fatigue")){ir<-c(ir,list(fitrow(q,update(f,as.formula(paste(".~.-current5+",v))),v,paste(cause,v,"separate")),fitrow(q,update(f,.~.-current5+palp+dysp+fatigue),v,paste(cause,v,"joint"))))}
}
write.csv(do.call(rbind,ir),file.path(o,"item_models.csv"),row.names=FALSE)
ho<-read("holt");ho<-merge(ho,m[,c("DEIDNUM","PEXDT")],by="DEIDNUM");ho<-ho[which(ho$HOLDT>=335&ho$HOLDT<=395&abs(ho$HOLDT-ho$PEXDT)<=30),]
write.csv(data.frame(window_records=nrow(ho),participants=length(unique(ho$DEIDNUM)),events=sum(m$event[m$DEIDNUM%in%ho$DEIDNUM])),file.path(o,"holter_availability.csv"),row.names=FALSE)
