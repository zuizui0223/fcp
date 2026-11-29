#!/usr/bin/env Rscript
# Re-examine the main ecological hypothesis with phylogenetic covariance,
# holding matched spatial taxa and predictor scales fixed. No observer split.
suppressPackageStartupMessages({library(ape);library(phylolm);library(jsonlite)})
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
d<-read.csv(gzfile(args[1]),stringsAsFactors=FALSE)
stopifnot(nrow(d)==4475,!anyDuplicated(d$inat_taxon_id),
          sum(d$source_n)==447500,sum(d$classifiable_n)==227107)
load(args[2])
tree<-GBOTB.extended.LCVP
stopifnot(inherits(tree,"phylo"),length(tree$tip.label)==73420)
d$tip<-gsub(" ","_",trimws(d$species),fixed=TRUE)
stopifnot(!anyDuplicated(d$tip),sum(d$tip %in% tree$tip.label)==3098)
d$exact_tip<-d$tip %in% tree$tip.label
base<-c("log_env_range_q90_km","log_colour_range_q90_km","env_n","colour_valid_n",
        "mean_temp","mean_precip","abs_latitude","log_thermal_breadth","log_moisture_breadth",
        "temp_seasonality","precip_seasonality")
radii<-c(50,250)
spatial<-unlist(lapply(radii,function(r)paste0(c("thermal_partition_","moisture_partition_","colour_partition_"),r)))
d0<-d[which(d$env_n>=20 & d$env_cells>=5 & d$colour_valid_n>=20),]
stopifnot(nrow(d0)==4333)
p<-d0[which(tolower(as.character(d0$repeated5))=="true" & complete.cases(d0[,spatial])),]
stopifnot(nrow(p)==1258)
allcols<-unique(c(base,"colour_D","hellinger_D","cohort",spatial,
                  unlist(lapply(radii,function(r)paste0(c("env_near_fraction_","colour_near_fraction_","hellinger_partition_"),r)))))
stopifnot(all(complete.cases(p[,allcols])))
numeric_cols<-setdiff(allcols,"cohort")
# Scale predictor columns on the same 1258-species parent. Keep response
# variables in original units; use separately standardized predictors.
for(k in numeric_cols){
  mu<-mean(p[[k]]);sd<-sqrt(mean((p[[k]]-mu)^2))
  stopifnot(is.finite(sd),sd>1e-10)
  p[[paste0("z_",k)]]<-(p[[k]]-mu)/sd
}
p$cohort<-factor(p$cohort)
q<-droplevels(p[p$exact_tip,])
tr<-keep.tip(tree,q$tip)
rownames(q)<-q$tip
q<-q[tr$tip.label,,drop=FALSE]
stopifnot(identical(rownames(q),tr$tip.label),all(tr$edge.length>=0))
zero<-sum(tr$edge.length==0)
if(zero)tr$edge.length[tr$edge.length==0]<-min(tr$edge.length[tr$edge.length>0])*1e-8
fitone<-function(radius,typ,omit){
  outcome<-paste0(if(typ=="categorical")"colour_partition_" else "hellinger_partition_",radius)
  diversity<-if(typ=="categorical")"colour_D" else "hellinger_D"
  target<-paste0("z_",c("thermal_partition_","moisture_partition_"),radius)
  covar<-c(if(omit)setdiff(base,"colour_valid_n")else base,diversity,
           paste0(c("env_near_fraction_","colour_near_fraction_"),radius))
  form<-reformulate(c(paste0("z_",covar),target,"cohort"),response=outcome)
  f0<-lm(form,data=p);f1<-lm(form,data=q)
  f2<-phylolm(form,data=q,phy=tr,model="lambda",boot=0)
  estimates<-coef(f2)[target]
  ses<-sqrt(diag(vcov(f2)))[target]
  stopifnot(all(is.finite(estimates)),all(is.finite(ses)),all(ses>0))
  # Eight primary coefficients (2 axes x 2 radii x 2 outcomes);
  # count-omitted specifications are descriptive robustness sensitivities.
  crit<-qnorm(1-.05/16)
  table<-data.frame(axis=c("thermal","moisture"),
       parent_ols=unname(coef(f0)[target]),exact_ols=unname(coef(f1)[target]),
       pgls=unname(estimates),se=unname(ses),
       lo95=unname(estimates-1.95996398454005*ses),hi95=unname(estimates+1.95996398454005*ses),
       family8_lo=unname(estimates-crit*ses),family8_hi=unname(estimates+crit*ses))
  list(outcome=outcome,n_parent=nrow(p),n_exact=nrow(q),lambda=unname(f2$optpar),
       omits_classifiable_photo_count=omit,coefficients=table)
}
results<-list()
for(r in radii)for(t in c("categorical","continuous")){
  results[[paste0(t,"_",r)]]<-list(full=fitone(r,t,FALSE),without_classifiable_count=fitone(r,t,TRUE))
}
j<-list(source_artifact_id=15189521587,source_taxa=4475,source_photos=447500,
        source_classified=227107,matched_parent=nrow(p),matched_exact=nrow(q),
        matched_genera=length(unique(q$genus)),backbone_tips=73420,zero_edges_floored=zero,
        tree_commit="7af3fb5152f691af2e4ec9d5e2e467d1b50505e9",primary_family=8,
        phylolm_version=as.character(packageVersion("phylolm")),ape_version=as.character(packageVersion("ape")),
        scope="Post hoc exact-tip PGLS of previously specified climate spatial organization hypotheses, common taxa and parent scaling across radii/outcomes. Both thermal and moisture partition included. Primary eight approximate Bonferroni Wald coefficients. Count-omission checks descriptive; absence of significance is not equivalence. No observer splits, no causal adaptation inference.",
        results=results)
write_json(j,file.path(args[3],"results.json"),pretty=TRUE,auto_unbox=TRUE,digits=16,na="null")
cat("FCP_CLIMATE_LANDSCAPE_PGLS_COMPLETE ",toJSON(j,auto_unbox=TRUE,digits=16,na="null"),"\n",sep="")
