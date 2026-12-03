source("manuscript_v5/prepare_v5.R")
o<-"manuscript_v7";m<-mdata;m$current5<-m$follow/5
f0<-Surv(time,event)~AGE+arm+af_type+htn+dm+hf+stroke+strata(gender)
f<-update(f0,.~.+rhythm+current5)
ref<-function(q,ff=f,term="current5",label=""){k<-coxph(ff,q);ss<-summary(k);cc<-ss$conf.int[term,];data.frame(analysis=label,N=k$n,events=k$nevent,HR=cc[1],lower=cc[3],upper=cc[4],p=ss$coefficients[term,5],row.names=NULL)}
# use raw creatinine and explicit unit field, never normalized value with mixed units
lab<-read("lab");stopifnot(!anyDuplicated(lab$DEIDNUM))
j<-match(m$DEIDNUM,lab$DEIDNUM);cre<-ifelse(lab$LBCREVL_UNIT[j]=="mg/dL",lab$LBCREVL[j],ifelse(lab$LBCREVL_UNIT[j]=="umol/L",lab$LBCREVL[j]/88.4,NA))
m$creatinine<-ifelse(lab$LBCREDT[j]<=0 & lab$LBCREDT[j]>=-365 & cre>=.2 & cre<=20,cre,NA)
md<-read("mdh");j<-match(m$DEIDNUM,md$DEIDNUM);m$dialysis<-ifelse(md$MDH12[j]%in%0:1,md$MDH12[j],NA)
med<-read("med");stopifnot(!anyDuplicated(med$DEIDNUM));j<-match(m$DEIDNUM,med$DEIDNUM)
for(v in c("MHXBB","MHXCAB","MHXDIG","MHXAMIO"))m[[v]]<-ifelse(med[[v]][j]%in%1:3,as.integer(med[[v]][j]==3),NA)
eq<-read("eq5d");eq<-merge(eq[which(eq$EQ5DVIS==4&eq$EQ5DDT>=335&eq$EQ5DDT<=395),],m[,c("DEIDNUM","PEXDT")],by="DEIDNUM");eq<-eq[abs(eq$EQ5DDT-eq$PEXDT)<=30,];eq$gap<-abs(eq$EQ5DDT-eq$PEXDT);eq<-eq[order(eq$DEIDNUM,eq$gap,eq$EQ5DDT),]
bad<-unlist(lapply(split(eq,eq$DEIDNUM),function(v){z<-v[v$gap==min(v$gap),];if(length(unique(z$EQANX))>1|length(unique(z$EQMOB))>1)z$DEIDNUM[1] else NULL}),use.names=FALSE)
eq<-eq[!eq$DEIDNUM%in%bad&!duplicated(eq$DEIDNUM),];j<-match(m$DEIDNUM,eq$DEIDNUM)
m$anxiety<-ifelse(eq$EQANX[j]%in%1:3,as.integer(eq$EQANX[j]>1),NA)
m$mobility<-ifelse(eq$EQMOB[j]%in%1:3,as.integer(eq$EQMOB[j]>1),NA)
rs<-list(ref(m,label="Reference"));avail<-list()
for(v in c("creatinine","dialysis","MHXBB","MHXCAB","MHXDIG","MHXAMIO","anxiety","mobility")){
 q<-m[!is.na(m[[v]]),];avail[[v]]<-data.frame(variable=v,n=nrow(q),events=sum(q$event),levels=length(unique(q[[v]])),min_group=if(v=="creatinine")NA else min(table(q[[v]])),min_events=if(v=="creatinine")NA else min(tapply(q$event,q[[v]],sum)))
 if(sum(q$event)>=30&&length(unique(q[[v]]))>1&&(v=="creatinine"||min(tapply(q$event,q[[v]],sum))>=5)) rs<-c(rs,list(ref(q,label=paste("Matched",v)),ref(q,update(f,as.formula(paste(".~.+",v))),label=paste("Adjusted",v))))
}
v<-c("creatinine","MHXBB","MHXCAB","MHXDIG","MHXAMIO","anxiety","mobility")
q<-m[complete.cases(m[,v]),]
if(sum(q$event)>=100)rs<-c(rs,list(ref(q,label="Matched joint"),ref(q,update(f,.~.+creatinine+MHXBB+MHXCAB+MHXDIG+MHXAMIO+anxiety+mobility),label="Joint additional clinical measures")))
write.csv(do.call(rbind,rs),file.path(o,"confounder_sensitivity.csv"),row.names=FALSE)
write.csv(do.call(rbind,avail),file.path(o,"confounder_availability.csv"),row.names=FALSE)
it<-read.csv("manuscript_v6/item_models.csv");it$holm_p<-p.adjust(it$p,method="holm");write.csv(it,file.path(o,"item_holm.csv"),row.names=FALSE)
# sex-stratified bootstrap; concordance restricted to within-sex comparable pairs per fitted model.
forms<-list(f0,update(f0,.~.+rhythm),update(f0,.~.+current5),f)
dif<-function(vals)c(symptoms_minus_clinical=vals[3]-vals[1],joint_minus_rhythm=vals[4]-vals[2],joint_minus_symptoms=vals[4]-vals[3])
calc<-function(tr,te){vapply(forms,function(form){k<-coxph(form,tr,model=TRUE,x=TRUE,y=TRUE);te$lp<-predict(k,newdata=te,type="lp",reference="zero");concordance(Surv(time,event)~lp+strata(gender),te,reverse=TRUE)$concordance},numeric(1))}
ap<-calc(m,m);set.seed(20261126); B<-500
bb<-replicate(B,{ii<-unlist(lapply(split(seq_len(nrow(m)),m$gender),function(z)sample(z,length(z),replace=T)));q<-m[ii,];tryCatch({a<-calc(q,q);v<-calc(q,m);c(dif(a),dif(a)-dif(v))},error=function(e)rep(NA_real_,6))})
delta<-dif(ap);ci<-t(apply(bb[1:3,,drop=FALSE],1,quantile,c(.025,.975),na.rm=TRUE));write.csv(data.frame(contrast=names(delta),apparent_delta=delta,lower=ci[,1],upper=ci[,2],optimism_corrected_delta=delta-rowMeans(bb[4:6,,drop=FALSE],na.rm=TRUE),successful=rowSums(is.finite(bb[1:3,,drop=FALSE]))),file.path(o,"concordance_bootstrap.csv"),row.names=FALSE)
