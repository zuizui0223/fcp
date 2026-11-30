#!/usr/bin/env Rscript
# Partition woody/nonwoody perennial colour diversity with fixed shared
# phylogenetic covariance. No observer division or new classification.
suppressPackageStartupMessages({library(ape);library(jsonlite)})
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4)
dir.create(args[4],recursive=TRUE,showWarnings=FALSE)
a<-read.csv(gzfile(args[1]),stringsAsFactors=FALSE)
b<-read.csv(gzfile(args[2]),stringsAsFactors=FALSE)
stopifnot(nrow(a)==4475,nrow(b)==4475,!anyDuplicated(a$inat_taxon_id),
          !anyDuplicated(b$inat_taxon_id),sum(a$source_n)==447500,sum(a$classifiable_n)==227107)
b<-b[match(a$inat_taxon_id,b$inat_taxon_id),]
stopifnot(identical(a$inat_taxon_id,b$inat_taxon_id),all(a$species==b$species))
keys<-c("categorical_white_baseline","categorical_chromatic_baseline",
        "continuous_white_baseline","continuous_chromatic_baseline")
stopifnot(all(keys %in% names(b)))
a[,keys]<-b[,keys]
for(z in list(c("colour_D",keys[1:2]),c("hellinger_D",keys[3:4]))) {
  good<-complete.cases(a[,z])
  stopifnot(any(good),max(abs(a[good,z[1]]-rowSums(a[good,z[2:3]])))<2e-9)
}
a$tip<-gsub(" ","_",trimws(a$species),fixed=TRUE)
stopifnot(!anyDuplicated(a$tip))
load(args[3])
tree<-GBOTB.extended.LCVP
stopifnot(inherits(tree,"phylo"),length(tree$tip.label)==73420,
          sum(a$tip %in% tree$tip.label)==3098)
base<-c("log_env_range_q90_km","log_colour_range_q90_km","env_n","colour_valid_n",
        "mean_temp","mean_precip","abs_latitude","log_thermal_breadth","log_moisture_breadth",
        "temp_seasonality","precip_seasonality")
d<-a[which(a$env_n>=20 & a$env_cells>=5 & a$colour_valid_n>=20 &
           a$lifecycle=="perennial" & a$woodiness %in% c("woody","non-woody") &
           complete.cases(a[,c(base,"colour_D","hellinger_D","cohort",keys)])),]
stopifnot(nrow(d)==2876)
mu<-sapply(d[,base],mean)
sd<-sapply(d[,base],function(x)sqrt(mean((x-mean(x))^2)))
stopifnot(all(sd>1e-10))
d[,base]<-sweep(sweep(as.matrix(d[,base]),2,mu,"-"),2,sd,"/")
d$T<-as.numeric(d$woodiness=="woody")
d$cohort<-factor(d$cohort)
x<-droplevels(d[d$tip %in% tree$tip.label,])
stopifnot(nrow(x)==2079,sum(x$T)==682)
tr<-keep.tip(tree,x$tip)
rownames(x)<-x$tip
x<-x[tr$tip.label,,drop=FALSE]
stopifnot(identical(rownames(x),tr$tip.label))
V0<-vcv.phylo(tr)[tr$tip.label,tr$tip.label]
stopifnot(all(is.finite(V0)),all(diag(V0)>0))
# Hold the exact previous total-outcome lambda fixed across colour components.
# The GLS linear projection is then exactly additive for white and chromatic.
# Use the previous exact-parent scaling and model to reproduce the total.
specs<-list(categorical=list(total="colour_D",white=keys[1],chromatic=keys[2],
                 lambda=.3485200433557029,reference=-.031884642445517544),
            continuous=list(total="hellinger_D",white=keys[3],chromatic=keys[4],
                 lambda=.46989393943273877,reference=-.012547175424752501))
models<-list(raw=character(0),
             cohort_and_photo_support=c("cohort","env_n","colour_valid_n"),
             full_except_classifiable_count=c(setdiff(base,"colour_valid_n"),"cohort"),
             full=c(base,"cohort"))
fit<-function(X,Y,R=NULL) {
  xn<-colnames(X); yn<-colnames(Y)
  if(!is.null(R)){X<-forwardsolve(t(R),X);Y<-forwardsolve(t(R),Y)}
  colnames(X)<-xn; colnames(Y)<-yn
  qrX<-qr(X)
  if(qrX$rank!=ncol(X))stop("rank deficient design")
  beta<-qr.coef(qrX,Y)
  res<-Y-X%*%beta
  df<-nrow(X)-ncol(X)
  Vb<-chol2inv(chol(crossprod(X)))
  ii<-match("T",xn)
  se<-sqrt(Vb[ii,ii]*colSums(res^2)/df)
  est<-beta[ii,]
  names(est)<-yn
  crit<-qt(1-.05/(2*6),df)
  cbind(estimate=est,se=se,nominal_lo=est-qt(.975,df)*se,
        nominal_hi=est+qt(.975,df)*se,family6_lo=est-crit*se,family6_hi=est+crit*se)
}
result<-list()
for(nm in names(specs)){
 s<-specs[[nm]]
 Y<-as.matrix(x[,c(s$total,s$white,s$chromatic)])
 colnames(Y)<-c("total","white","chromatic")
 Y<-cbind(Y,white_minus_chromatic=Y[,2]-Y[,3])
 V<-s$lambda*V0
 diag(V)<-diag(V0)
 R<-chol(V)
 res<-list()
 for(m in names(models)){
   X<-model.matrix(reformulate(c("T",models[[m]])),x)
   ols<-fit(X,Y)
   gls<-fit(X,Y,R)
   stopifnot(abs(gls["total","estimate"]-sum(gls[c("white","chromatic"),"estimate"]))<1e-9)
   if(m=="full")stopifnot(abs(gls["total","estimate"]-s$reference)<1e-5)
   res[[m]]<-list(ols=as.data.frame(ols),fixed_lambda_gls=as.data.frame(gls))
 }
 # Row names in JSON data frames are not reliable; include explicit labels.
 for(m in names(res)) for(k in names(res[[m]])) {
   tab<-res[[m]][[k]];tab$outcome<-rownames(tab)
   res[[m]][[k]]<-tab
 }
 result[[nm]]<-list(lambda=s$lambda,reference_total=s$reference,models=res,
          raw_means=lapply(split(seq_len(nrow(x)),x$woodiness),function(ii) as.list(colMeans(Y[ii,,drop=FALSE]))))
}
j<-list(source_taxa=4475,source_photos=447500,source_classified=227107,
        parent_perennials=nrow(d),exact_perennials=nrow(x),
        woody=sum(x$T),nonwoody=sum(x$T==0),primary_family=6,
        inference="Fixed prior total-outcome Pagel lambda and same species/design across components. Six focal full-model GLS coefficients (white, chromatic, their difference for two colour measures), approximate Bonferroni t intervals conditional on fitted covariance. Total reproduction and reduced models descriptive. Adjustment reversal is not causal mediation. Photographic appearance, not molecular pigments, inheritance or fitness.",
        results=result)
write_json(j,file.path(args[4],"results.json"),pretty=TRUE,auto_unbox=TRUE,digits=16,na="null")
cat("FCP_GROWTH_FORM_COMPONENTS_COMPLETE ",toJSON(j,auto_unbox=TRUE,digits=16,na="null"),"\n",sep="")
