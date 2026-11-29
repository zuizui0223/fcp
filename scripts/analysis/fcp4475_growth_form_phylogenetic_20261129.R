#!/usr/bin/env Rscript
# Exact-name backbone PGLS; no grafted species or observer splitting.
suppressPackageStartupMessages({library(ape); library(phylolm); library(jsonlite); library(V.PhyloMaker2)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2) stop("usage: Rscript script.R species_ledger.csv.gz output_dir")
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
d <- read.csv(gzfile(args[1]),stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(nrow(d)==4475, length(unique(d$inat_taxon_id))==4475,
          sum(d$source_n)==447500,sum(d$classifiable_n)==227107)
data("GBOTB.extended.LCVP",package="V.PhyloMaker2")
tree <- GBOTB.extended.LCVP
stopifnot(inherits(tree,"phylo"),length(tree$tip.label)>70000,
          !anyDuplicated(tree$tip.label),all(is.finite(tree$edge.length)))
d$tip <- gsub(" ","_",trimws(d$species),fixed=TRUE)
stopifnot(!anyDuplicated(d$tip))
d$exact_lcvp_tip <- d$tip %in% tree$tip.label
d$strategy <- "other_or_unknown"
d$strategy[d$lifecycle=="perennial" & d$woodiness=="woody" & !is.na(d$lifecycle) & !is.na(d$woodiness)] <- "perennial_woody"
d$strategy[d$lifecycle=="perennial" & d$woodiness=="non-woody" & !is.na(d$lifecycle) & !is.na(d$woodiness)] <- "perennial_nonwoody"
d$strategy[d$lifecycle=="annual" & d$woodiness=="non-woody" & !is.na(d$lifecycle) & !is.na(d$woodiness)] <- "annual_nonwoody"
base <- c("log_env_range_q90_km","log_colour_range_q90_km","env_n","colour_valid_n",
          "mean_temp","mean_precip","abs_latitude","log_thermal_breadth","log_moisture_breadth",
          "temp_seasonality","precip_seasonality")
thermal <- "thermal_partition_250"
extra <- c("env_near_fraction_250","colour_near_fraction_250",thermal,"moisture_partition_250")
eligible <- d[which(d$env_n>=20 & d$env_cells>=5 & d$colour_valid_n>=20),]
spatial_cols <- c("thermal_partition_50","moisture_partition_50","colour_partition_50",
                  "thermal_partition_250","moisture_partition_250","colour_partition_250")
spatial <- eligible[which(tolower(as.character(eligible$repeated5))=="true" &
                             complete.cases(eligible[,spatial_cols])),]
stopifnot(nrow(eligible)==4333,nrow(spatial)==1258)
comparisons <- list(woodiness_within_perennials=c("perennial_woody","perennial_nonwoody"),
                    annuality_within_nonwoody=c("annual_nonwoody","perennial_nonwoody"))
# Eight focal coefficients (2 comparisons x 2 diversity effects + 2 thermal
# interactions). Other terms are reported descriptively.
family <- 8
one <- function(x,outcome,levels,covars,interaction=FALSE) {
    x <- x[x$strategy %in% levels & complete.cases(x[,c(outcome,covars,"cohort")]),]
    n_parent <- nrow(x)
    # Scale nuisance covariates on the identical full parent BEFORE tree
    # matching, so the original and exact-tip models share a physical scale.
    means <- sapply(x[,covars,drop=FALSE],mean)
    sds <- sapply(x[,covars,drop=FALSE],function(v)sqrt(mean((v-mean(v))^2)))
    if(any(!is.finite(sds)) || any(sds<=1e-10))
       return(list(status="constant_covariate",n_parent=n_parent))
    x[,covars] <- sweep(sweep(as.matrix(x[,covars]),2,means,"-"),2,sds,"/")
    x$T <- as.numeric(x$strategy==levels[1])
    x$cohort <- factor(x$cohort)
    rhs <- c("T",covars,"cohort",if(interaction)paste0("T:",thermal))
    f <- reformulate(rhs,response=outcome)
    target <- if(interaction) paste0("T:",thermal) else "T"
    # Ordinary fits on all eligible vs exactly matched species distinguish
    # coverage from phylogenetic correction. Ordinary intervals deliberately
    # not promoted as genus-cluster inferential results.
    parent_fit <- lm(f,data=x)
    parent_est <- unname(coef(parent_fit)[target])
    x <- droplevels(x[x$exact_lcvp_tip,])
    n <- nrow(x)
    group_n <- table(factor(x$strategy,levels=levels))
    meta <- list(n_parent=n_parent,n_exact=n,coverage=n/n_parent,
                 level_counts=as.list(group_n),n_genera=length(unique(x$genus)),
                 parent_ols=parent_est,target=target,
                 thermal_partition_sd=if(interaction)unname(sds[thermal]) else NULL)
    if(n<100 || any(group_n<30))
       return(c(meta,list(status="insufficient_exact_tip_support")))
    tr <- keep.tip(tree,x$tip)
    rownames(x) <- x$tip
    x <- x[tr$tip.label,,drop=FALSE]
    stopifnot(identical(rownames(x),tr$tip.label))
    # Remove any zero-length branches only by a documented numerical floor.
    if(any(tr$edge.length<0)) stop("negative tree edge lengths")
    zero <- sum(tr$edge.length==0)
    if(zero) tr$edge.length[tr$edge.length==0] <- min(tr$edge.length[tr$edge.length>0])*1e-8
    if(qr(model.matrix(f,x))$rank<ncol(model.matrix(f,x)))
       return(c(meta,list(status="rank_deficient",zero_edges_floored=zero)))
    fit0 <- lm(f,data=x)
    # Estimate Pagel lambda via ML with phylolm's tree-pruning algorithms.
    # A Brownian covariance scaled by lambda is not an actual genetic tree
    # for these photographed plants.
    fit <- tryCatch(phylolm(f,data=x,phy=tr,model="lambda",boot=0),
                    error=function(e)e)
    if(inherits(fit,"error"))
       return(c(meta,list(status="pgls_failed",error=conditionMessage(fit),zero_edges_floored=zero)))
    est <- unname(coef(fit)[target])
    se <- unname(sqrt(diag(vcov(fit)))[target])
    if(!is.finite(est)||!is.finite(se)||se<=0)
       return(c(meta,list(status="invalid_pgls_uncertainty")))
    list(status="estimable",n_parent=n_parent,n_exact=n,coverage=n/n_parent,
         level_counts=as.list(group_n),n_genera=length(unique(x$genus)),
         target=target,parent_ols=parent_est,exact_ols=unname(coef(fit0)[target]),
         lambda=unname(fit$optpar),pgls=est,se=se,
         marginal95=est+c(-1,1)*qnorm(.975)*se,
         bonferroni8_approx95=est+c(-1,1)*qnorm(1-.05/(2*family))*se,
         zero_edges_floored=zero,
         thermal_partition_sd=if(interaction)unname(sds[thermal]) else NULL)
}
tests <- list()
for(nm in names(comparisons)) {
    lev <- comparisons[[nm]]
    # Enforce identical categorical/continuous response support.
    a <- eligible[eligible$strategy %in% lev &
       complete.cases(eligible[,c(base,"colour_D","hellinger_D")]),]
    b <- spatial[spatial$strategy %in% lev &
       complete.cases(spatial[,c(base,extra,"colour_D","hellinger_D",
                                 "colour_partition_250","hellinger_partition_250")]),]
    tests[[nm]] <- list(
       colour_D=one(a,"colour_D",lev,base),
       hellinger_D=one(a,"hellinger_D",lev,base),
       thermal_colour_partition_250=one(b,"colour_partition_250",lev,c(base,extra,"colour_D"),TRUE),
       thermal_hellinger_partition_250=one(b,"hellinger_partition_250",lev,c(base,extra,"hellinger_D"),TRUE))
}
coverage <- lapply(split(d,d$strategy),function(x) list(n=nrow(x),exact=sum(x$exact_lcvp_tip)))
receipt <- list(source_artifact_id=15189521587,
                source_artifact_sha256="19e4daf3c7c1a73bf1ae5f5a98e0eb0c689408ff0cb4a737fc37329a2aa34239",
                source_taxa=nrow(d),source_photos=sum(d$source_n),source_classified=sum(d$classifiable_n),
                backbone="GBOTB.extended.LCVP (V.PhyloMaker2)",backbone_commit="7af3fb5152f691af2e4ec9d5e2e467d1b50505e9",
                backbone_tips=length(tree$tip.label),exact_tips=sum(d$exact_lcvp_tip),
                strategy_coverage=coverage,primary_family=family,
                phylolm_version=as.character(packageVersion("phylolm")),ape_version=as.character(packageVersion("ape")),
                scope="Exploratory exact-name backbone comparison. Unmatched species not grafted or synonym-imputed. PGLS model lambda estimates shared phylogenetic covariance; normal Wald intervals conditional on fitted covariance, not causal evolutionary effects. OLS is descriptive. Photo-colour data, not inherited morphs or measured fitness. No observer split.",
                tests=tests)
write.csv(d[,c("inat_taxon_id","species","genus","strategy","tip","exact_lcvp_tip")],
          file.path(args[2],"phylogeny_match_ledger.csv"),row.names=FALSE)
write_json(receipt,file.path(args[2],"results.json"),pretty=TRUE,auto_unbox=TRUE,digits=16,na="null",null="null")
cat("FCP_EXACT_BACKBONE_PGLS_COMPLETE ",toJSON(receipt,auto_unbox=TRUE,digits=16,na="null",null="null"),"\n",sep="")
