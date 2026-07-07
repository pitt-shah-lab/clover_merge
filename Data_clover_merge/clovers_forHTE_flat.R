

machine<-"C:/Users/vbtal/OneDrive - University of Pittsburgh/"
#machine<-"C:/Users/VIT13/OneDrive - University of Pittsburgh/"
dat.dir<-"_BoxMigration/BIOLINCC Data/Data/data/csv/"
mbcf.dir<-"_BoxMigration/Dissertation/SFB-BART/Missing Data BCF/Gaussian/Updated Apr 2026 v2/"

egdt<-read.csv(paste0(machine,"_BoxMigration/BIOLINCC Data/Data/Curated datasets/xvars_egdt.csv"))[,-1]
other<-read.csv(paste0(machine,"_BoxMigration/BIOLINCC Data/Data/Curated datasets/xvars_other.csv"))[,-1]
yw<-read.csv(paste0(machine,"_BoxMigration/BIOLINCC Data/Data/Curated datasets/yw.csv"))[,-1]

maindat<-read.csv(paste0(machine,dat.dir,"DATASET.csv"))
maindat<-maindat[maindat$intervalname=="Baseline",]
maindat$deathdt[is.na(maindat$deathdt)]<-999999
maindat$surv_day4<-1*(maindat$deathdt>=4)
maindat<-maindat[,c("id","surv_day4")]

dat<-merge(yw[,c(1,2,3,5)],egdt,by="id")
dat<-merge(dat,other,by="id")
dat<-merge(dat,maindat,by="id")

#ds0<-dat[dat$surv_day4==1,]  # drop 72 patients who did not survive until the end of day 3
ds0<-dat

# log transform variables with missing values that are approximately
# gaussian after transform

ds0$bili[ds0$bili==0]<-NA  # one value was exactly 0
ds0$ln_bili<-log(ds0$bili)
ds0$ln_g<-log(ds0$g)
ds0$ln_lac<-log(ds0$lac)
ds0$sqrt_plt<-sqrt(ds0$plt)
ds0$wbc[ds0$wbc==0]<-NA
ds0$ln_wbc<-log(ds0$wbc)
ds0$ln_bmi<-log(ds0$bmi)

# clean up and categorize a bit the ordinal variables

# ds0$gcs_cat<-ds0$gcs
# ds0$gcs_cat[ds0$gcs_cat<=5]<-5
# 
# ds0$charlson_cat<-ds0$charlson
# ds0$charlson_cat[ds0$charlson_cat>=8]<-8
# 
# ds0$o2sat_cat<-ds0$o2sat
# ds0$o2sat_cat[ds0$o2sat_cat==98.3]<-98.3
# ds0$o2sat_cat[ds0$o2sat_cat<=90]<-90
# 
# ds0$s2f_cat <- ds0$s2f
# ds0$s2f_cat[ds0$s2f == 0.21 ] <- 1
# ds0$s2f_cat[ds0$s2f > 0.21 & ds0$s2f <= 0.27] <- 2
# ds0$s2f_cat[ds0$s2f > 0.27 & ds0$s2f <= 0.35] <- 3
# ds0$s2f_cat[ds0$s2f > 0.35 & ds0$s2f <= 0.50] <- 4
# ds0$s2f_cat[ds0$s2f > 0.50] <- 5


# drop pao2 and covid--too much missing

# continuous variables; impute missing with lm, or no missing (age, sbp, sofa)
norm.vars<-c("age","temp","rr","hr","map","sbp",
             "sofa","albumin","ln_bili",
             "cr","bun","ln_g","ln_lac","sqrt_plt",
             "ln_wbc","hgb","na","bicarb","prefluid",
             "ln_bmi","gcs","charlson","o2sat","s2f")

# impute missing with ordinal probit
#ord.vars<-c("gcs_cat","charlson_cat","o2sat_cat","s2f_cat")  #impute using ordinal probit sequential regressions 

# Impute missing with binary probit
bin.vars<-c("site_lung","site_abdom","site_urine","mv",
            "vaso","ards","dial","chf","copd",
            "liver","kidney")

train<-ds0[,c("id","inhosp90","sofa_diff","w",norm.vars,bin.vars)]

write.csv(train,paste0(machine,"_BoxMigration/BIOLINCC Data/clovers_forHTE_flat.csv"))
