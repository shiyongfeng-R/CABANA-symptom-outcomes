# Exploratory local aggregate feasibility analysis. Raw rows never printed or exported.
suppressPackageStartupMessages(library(haven))
suppressPackageStartupMessages(library(survival))
root <- file.path(Sys.getenv("HOME"),"Downloads/CABANA_2023a/data/SAS")
read <- function(n) read_sas(file.path(root,paste0(n,".sas7bdat")))
lmday <- 395
min_items <- as.integer(Sys.getenv("MAFSI_MIN_ITEMS","10"))
stopifnot(min_items %in% c(5,10))
b <- read("arh"); a <- read("assessfu"); r <- read("rand"); ec <- read("ecg"); st <- read("status"); d <- read("death"); h <- read("hosp"); br <- read("brreport")
sf <- function(x,cols) { m<-as.matrix(x[,cols]); m[!m %in% 1:5]<-NA; ifelse(rowSums(!is.na(m))>=min_items,rowMeans(m-1,na.rm=TRUE)*10,NA_real_) }
b$base<-sf(b,paste0("ARHSYM",sprintf("%02d",1:10)))
a$follow<-sf(a,paste0("AFSYM",sprintf("%02d",1:10)))
a<-a[a$VISIT=="vsMTH12" & !is.na(a$PEXDT) & a$PEXDT>=335 & a$PEXDT<=lmday,]
stopifnot(!anyDuplicated(b$DEIDNUM),!anyDuplicated(a$DEIDNUM),!anyDuplicated(r$DEIDNUM))
x<-merge(r[,c("DEIDNUM","AGE","GENDER","RNDARM")],b[,c("DEIDNUM","base")],by="DEIDNUM",all.x=TRUE)
x<-merge(x,a[,c("DEIDNUM","PEXDT","follow")],by="DEIDNUM",all.x=TRUE)
cat("Original randomized:",nrow(x),"baseline complete:",sum(!is.na(x$base)),"12mo window complete:",sum(!is.na(x$follow)),"paired:",sum(complete.cases(x[,c("base","follow")])),"\n")
# Confirm rhythm recorded by the landmark; use nearest ECG to symptom assessment, within 30 days, only sinus/AF/AFL/AT.
ee<-ec[!is.na(ec$ECGDT)&ec$ECGDT>=335&ec$ECGDT<=lmday&ec$ECGPRHYM%in%c(1,2,3,5),c("DEIDNUM","ECGDT","ECGPRHYM")]
ee<-merge(ee,x[,c("DEIDNUM","PEXDT")],by="DEIDNUM")
ee<-ee[!is.na(ee$PEXDT)&abs(ee$ECGDT-ee$PEXDT)<=30,]
ee$gap<-abs(ee$ECGDT-ee$PEXDT)
ee<-ee[order(ee$DEIDNUM,ee$gap,ee$ECGDT),]
# Exclude unresolved conflicting same-day rhythm records at same nearest timing.
bad<-unlist(lapply(split(ee,ee$DEIDNUM),function(z){m<-z[z$gap==min(z$gap),];if(length(unique(m$ECGPRHYM))>1) z$DEIDNUM[1] else NULL}),use.names=FALSE)
ee<-ee[!ee$DEIDNUM%in%bad & !duplicated(ee$DEIDNUM),]
x<-merge(x,ee[,c("DEIDNUM","ECGPRHYM")],by="DEIDNUM",all.x=TRUE)
# Latest documented status visit is conservative censoring date; no assumptions of complete follow-up.
# CRF-verified actual contact rather than scheduled missed visit.
fu<-rbind(data.frame(DEIDNUM=st$DEIDNUM[which(st$STATVIST==1)],day=st$STVISDT[which(st$STATVIST==1)]),
 data.frame(DEIDNUM=st$DEIDNUM[which(st$STATVIST==0 & st$CONSTNO==1)],day=st$MSDVTDT[which(st$STATVIST==0 & st$CONSTNO==1)]),
 data.frame(DEIDNUM=st$DEIDNUM[which(st$STATVIST==0 & st$CONSTNO==3)],day=st$LOSTDT[which(st$STATVIST==0 & st$CONSTNO==3)]),
 data.frame(DEIDNUM=st$DEIDNUM[which(st$STATVIST==0 & st$CONSTNO==4)],day=st$WDCONDT[which(st$STATVIST==0 & st$CONSTNO==4)]))
allfu<-read("assessfu")
fu<-rbind(fu,data.frame(DEIDNUM=allfu$DEIDNUM,day=allfu$PEXDT))
fu<-fu[!is.na(fu$day)&fu$day>=0,]
last<-aggregate(day~DEIDNUM,fu,max);names(last)[2]<-"STVISDT"
dead<-aggregate(DTHDT~DEIDNUM,d,min)
x<-merge(x,last,by="DEIDNUM",all.x=TRUE);x<-merge(x,dead,by="DEIDNUM",all.x=TRUE)
# An event after last status date establishes later event ascertainment.
hh<-h[!is.na(h$HSPADMDT)&h$HSPADMDT>lmday&h$HSPTYPE==2&h$HSPREAS==1,]
hh<-hh[!is.na(hh$DEIDNUM),]
hc<-aggregate(HSPADMDT~DEIDNUM,hh,min)
x<-merge(x,hc,by="DEIDNUM",all.x=TRUE)
x$eventday<-pmin(ifelse(is.na(x$DTHDT)|x$DTHDT<=lmday,Inf,x$DTHDT),ifelse(is.na(x$HSPADMDT),Inf,x$HSPADMDT))
x$last<-pmax(x$STVISDT,ifelse(is.finite(x$eventday),x$eventday,NA),na.rm=TRUE)
x$keep<-complete.cases(x[,c("base","follow","ECGPRHYM")]) & (is.na(x$DTHDT)|x$DTHDT>lmday) & !is.na(x$last)&x$last>lmday
z<-x[x$keep,]
z$improve<-z$base-z$follow
z$rhythm<-factor(ifelse(z$ECGPRHYM==1,"SR","AF_AFL_AT"))
z$event<-as.integer(is.finite(z$eventday)&z$eventday<=z$last)
z$time<-pmin(z$last,z$eventday)-lmday
cat("Paired scores plus contemporaneous documented ECG and later observation:",nrow(z),"events",sum(z$event),"followup median days",median(z$time),"\n")
# Benchmark-based delta >=2 frequency points, not a validated individual responder cutoff. Restrict display to baseline >=2.
zz<-z[z$base>=2,]
zz$group<-factor(paste(ifelse(zz$improve>=2,"improved","not_improved"),zz$rhythm,sep="/"))
print(aggregate(cbind(n=rep(1,nrow(zz)),events=zz$event)~group,zz,sum))
cat("All screened rhythm/event tally:\n");print(aggregate(cbind(n=rep(1,nrow(z)),events=z$event)~rhythm,z,sum))
cat("Continuous improvement score summary (all eligible):",paste(summary(z$improve),collapse="|"),"\n")
# CRF-confirmed clinical variables, fixed before fit.
mh<-read("mdh")
bi<-as.data.frame(b[,c("DEIDNUM","ARHTYPE")]);bi$af_type<-factor(ifelse(bi$ARHTYPE==1,"Paroxysmal","Nonparoxysmal"))
mh<-as.data.frame(mh[,c("DEIDNUM","MDH01","MDH02","MDH08","MDHCVA","MDHTIA")])
mh$stroke<-ifelse(mh$MDHCVA==1|mh$MDHTIA==1,1,ifelse(mh$MDHCVA==0&mh$MDHTIA==0,0,NA))
names(mh)[2:4]<-c("htn","dm","hf")
z<-merge(z,bi[,c("DEIDNUM","af_type")],by="DEIDNUM",all.x=TRUE)
z<-merge(z,mh[,c("DEIDNUM","htn","dm","hf","stroke")],by="DEIDNUM",all.x=TRUE)
z$gender<-factor(z$GENDER);z$arm<-factor(ifelse(z$RNDARM==1,"Ablation","Drug therapy"))
z$rhythm<-factor(z$rhythm,levels=c("AF_AFL_AT","SR")); z$improve5<-z$improve/5
req<-c("AGE","gender","arm","base","af_type","htn","dm","hf","stroke","rhythm","improve5","time","event")
print(colSums(is.na(z[,req])))
mdata<-z[complete.cases(z[,req]),]
stopifnot(all(mdata$time>0),!anyDuplicated(mdata$DEIDNUM))
mdata$g<-factor(paste(ifelse(mdata$improve>=2,"Improved","Not improved"),ifelse(mdata$rhythm=="SR","SR","AF/AFL/AT"),sep=" / "),
 levels=c("Improved / SR","Not improved / SR","Improved / AF/AFL/AT","Not improved / AF/AFL/AT"))
f0<-Surv(time,event)~ AGE+arm+base+af_type+htn+dm+hf+stroke+strata(gender)
f1<-update(f0,.~.+rhythm);f2<-update(f1,.~.+improve5)
fits<-lapply(list(f0,f1,f2),function(f)coxph(f,data=mdata,x=TRUE,y=TRUE,model=TRUE))
cat("MAFSI required items:",min_items,"\n")
cat("Formal complete case:",nrow(mdata),sum(mdata$event),"\n")
print(anova(fits[[1]],fits[[2]],fits[[3]],test="Chisq"))
print(summary(fits[[3]])$conf.int)
print(cox.zph(fits[[3]])$table)
