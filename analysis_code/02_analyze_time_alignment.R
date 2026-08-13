source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]), winslash="/")), "00_utils.R"), encoding="UTF-8")
suppressPackageStartupMessages({library(nnet); library(brglm2)})

log_message("Analysing time alignment, two-stage reporting patterns, and common support")
aria<-fread(file.path(V14_ROOT,"data","processed","faers_aria_reporting_patterns_v1_4.csv"),encoding="UTF-8",na.strings=c("","NA"))

full_formula4 <- aria_phenotype4 ~ target_group + report_submission_type + design_time_z + age_category + sex_category + reporter_category + country_category + other_concomitant_count_category
reduced_formula4 <- update(full_formula4,.~.-target_group)
stage1_formula <- coding_typed ~ target_group + report_submission_type + design_time_z + age_category + sex_category + reporter_category + country_category + other_concomitant_count_category
stage1_reduced <- update(stage1_formula,.~.-target_group)
stage2_formula <- aria_phenotype4 ~ target_group + report_submission_type + design_time_z + age_category + sex_category + reporter_category + country_category + other_concomitant_count_category
stage2_reduced <- update(stage2_formula,.~.-target_group)

std_binary <- function(fit,ref){
  lev<-levels(ref$target_group); rbindlist(lapply(lev,function(drug){nd<-copy(ref);nd[,target_group:=factor(drug,levels=lev)];data.table(target_group=drug,endpoint="TYPED_VS_UNSPECIFIED",probability=mean(predict(fit,newdata=nd,type="response"))) }))
}
std_stage2 <- function(fit,ref){
  lev<-levels(ref$target_group); outcomes<-c("E_ONLY","H_ONLY","E_PLUS_H")
  rbindlist(lapply(lev,function(drug){nd<-copy(ref);nd[,target_group:=factor(drug,levels=lev)];pr<-as.data.table(predict(fit,newdata=nd,type="probs"));data.table(target_group=drug,endpoint=paste0(outcomes,"_AMONG_TYPED"),probability=as.numeric(colMeans(pr[,..outcomes]))) }))
}
bin_diag<-function(formula,data,fit,model){x<-model.matrix(formula,data=data);b<-coef(fit);se<-sqrt(diag(vcov(fit)));mn<-min(table(data$coding_typed));data.table(model=model,n=nrow(data),minimum_outcome_n=mn,effective_df=ncol(x),minimum_outcome_per_df=mn/ncol(x),design_rank=qr(x)$rank,design_columns=ncol(x),condition_number=kappa(x,exact=FALSE),converged=isTRUE(fit$converged),max_abs_beta=max(abs(b),na.rm=TRUE),max_standard_error=max(se,na.rm=TRUE),stable=isTRUE(fit$converged)&&qr(x)$rank==ncol(x)&&kappa(x,exact=FALSE)<30&&mn/ncol(x)>=10&&max(abs(b),na.rm=TRUE)<10&&max(se,na.rm=TRUE)<10)}
glm_lrt<-function(reduced,full,name){a<-anova(reduced,full,test="LRT");data.table(test=name,status="OK",df=a$Df[2],likelihood_ratio_chisq=a$Deviance[2],p_value=a$`Pr(>Chi)`[2])}

design_ids<-names(TIME_DESIGNS)
design_data<-list(); count_rows<-list(); omnibus_rows<-list(); diagnostic_rows<-list(); point_rows<-list(); coef_rows<-list()
for(design in design_ids){
  raw<-select_time_design(aria,design); z<-prepare_model_data(raw); design_data[[design]]<-z
  count_rows[[design]]<-z[,.(n=.N),by=.(design_id,target_group,aria_phenotype4)][,denominator:=sum(n),by=.(design_id,target_group)][,percent:=safe_prop(n,denominator)]

  m4<-fit_multinom_safe(full_formula4,z);m4r<-fit_multinom_safe(reduced_formula4,z)
  s1<-glm(stage1_formula,data=z,family=binomial());s1r<-glm(stage1_reduced,data=z,family=binomial())
  typed<-droplevels(z[aria_phenotype4!="UNSPECIFIED"]);s2<-fit_multinom_safe(stage2_formula,typed);s2r<-fit_multinom_safe(stage2_reduced,typed)
  omnibus_rows[[paste0(design,"_4")]]<-lr_compare(m4r,m4,paste(design,"FOUR_CATEGORY_3DF"))[,`:=`(design_id=design,stage="FOUR_CATEGORY")]
  omnibus_rows[[paste0(design,"_1")]]<-glm_lrt(s1r,s1,paste(design,"TYPED_VS_UNSPECIFIED"))[,`:=`(design_id=design,stage="STAGE1_CODING_COMPLETENESS")]
  omnibus_rows[[paste0(design,"_2")]]<-lr_compare(s2r,s2,paste(design,"TYPED_THREE_CATEGORY_2DF"))[,`:=`(design_id=design,stage="STAGE2_TYPED_COMPOSITION")]
  diagnostic_rows[[paste0(design,"_4")]]<-multinom_diagnostics(full_formula4,z,m4,paste0(design,"_FOUR_CATEGORY"))[,`:=`(design_id=design,stage="FOUR_CATEGORY")]
  diagnostic_rows[[paste0(design,"_1")]]<-bin_diag(stage1_formula,z,s1,paste0(design,"_STAGE1"))[,`:=`(design_id=design,stage="STAGE1_CODING_COMPLETENESS")]
  diagnostic_rows[[paste0(design,"_2")]]<-multinom_diagnostics(stage2_formula,typed,s2,paste0(design,"_STAGE2"))[,`:=`(design_id=design,stage="STAGE2_TYPED_COMPOSITION")]
  p<-rbind(std_binary(s1,z),std_stage2(s2,typed));p[,design_id:=design]
  w<-dcast(p,design_id+endpoint~target_group,value.var="probability");w[,probability_difference_lecanemab_minus_donanemab:=LECANEMAB-DONANEMAB];point_rows[[design]]<-w
  ix<-which(names(coef(s1))=="target_groupLECANEMAB");coef_rows[[design]]<-data.table(design_id=design,stage="STAGE1_CODING_COMPLETENESS",term="LECANEMAB_VS_DONANEMAB",estimate=coef(s1)[ix],std_error=sqrt(diag(vcov(s1)))[ix],odds_ratio=exp(coef(s1)[ix]),conf_low=exp(coef(s1)[ix]-1.96*sqrt(diag(vcov(s1)))[ix]),conf_high=exp(coef(s1)[ix]+1.96*sqrt(diag(vcov(s1)))[ix]))
}
write_table(rbindlist(count_rows),"faers_time_alignment_design_counts.csv")
write_table(rbindlist(omnibus_rows,fill=TRUE),"faers_time_alignment_omnibus_tests.csv")
write_table(rbindlist(diagnostic_rows,fill=TRUE),"faers_two_stage_model_diagnostics.csv")
write_table(rbindlist(coef_rows),"faers_stage1_coding_completeness_effects.csv")

# Stratified case bootstrap; models are refit and standardized to each design's pooled empirical covariates.
reps<-suppressWarnings(as.integer(Sys.getenv("ARIA_V14_BOOTSTRAP_REPS",V14_BOOTSTRAP_REPS)));if(!is.finite(reps)||reps<1L)reps<-V14_BOOTSTRAP_REPS
RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(V14_RANDOM_SEED)
boot_rows<-vector("list",length(design_ids)*reps);k<-0L
for(design in design_ids){
  ref<-design_data[[design]]; ids_by_drug<-split(seq_len(nrow(ref)),ref$target_group)
  for(b in seq_len(reps)){
    k<-k+1L;idx<-unlist(lapply(ids_by_drug,function(ii)sample(ii,length(ii),replace=TRUE)),use.names=FALSE);bs<-ref[idx]
    ans<-tryCatch({
      s1<-glm(stage1_formula,data=bs,family=binomial());typed<-droplevels(bs[aria_phenotype4!="UNSPECIFIED"]);s2<-fit_multinom_safe(stage2_formula,typed,hess=FALSE)
      if(is_fit_error(s2))stop(s2$error);p<-rbind(std_binary(s1,ref),std_stage2(s2,droplevels(ref[aria_phenotype4!="UNSPECIFIED"])));w<-dcast(p,endpoint~target_group,value.var="probability");w[,`:=`(design_id=design,replicate=b,probability_difference_lecanemab_minus_donanemab=LECANEMAB-DONANEMAB)];w
    },error=function(e)NULL);boot_rows[[k]]<-ans
  }
  log_message("Two-stage bootstrap ",design,": ",reps," requested")
}
boot<-rbindlist(boot_rows,use.names=TRUE,fill=TRUE)
bsum<-boot[,.(donanemab_conf_low=quantile(DONANEMAB,.025,na.rm=TRUE),donanemab_conf_high=quantile(DONANEMAB,.975,na.rm=TRUE),lecanemab_conf_low=quantile(LECANEMAB,.025,na.rm=TRUE),lecanemab_conf_high=quantile(LECANEMAB,.975,na.rm=TRUE),difference_conf_low=quantile(probability_difference_lecanemab_minus_donanemab,.025,na.rm=TRUE),difference_conf_high=quantile(probability_difference_lecanemab_minus_donanemab,.975,na.rm=TRUE),successful_replicates=uniqueN(replicate)),by=.(design_id,endpoint)]
points<-rbindlist(point_rows);final<-merge(points,bsum,by=c("design_id","endpoint"),all.x=TRUE);write_table(final,"faers_two_stage_standardized_probabilities.csv")
write_processed(boot,"faers_two_stage_bootstrap_replicates.csv")
write_table(boot[,.(requested_replicates=reps,successful_replicates=uniqueN(replicate),success_percent=100*uniqueN(replicate)/reps,decision=if(uniqueN(replicate)>=min(950L,ceiling(.95*reps)))"PASS"else"FAIL"),by=design_id],"faers_two_stage_bootstrap_diagnostics.csv")

# Product propensity, overlap, common support, and balance in the accelerated Q0-Q7 design.
p<-copy(design_data$ACCELERATED_APPROVAL);p[,product_lecanemab:=as.integer(target_group=="LECANEMAB")]
ps_formula<-product_lecanemab ~ report_submission_type + design_time_z + age_category + sex_category + reporter_category + country_category + other_concomitant_count_category
psfit<-glm(ps_formula,data=p,family=binomial());p[,propensity_score:=predict(psfit,type="response")];p[,overlap_weight:=fifelse(product_lecanemab==1L,1-propensity_score,propensity_score)];p[,common_support_01_09:=as.integer(propensity_score>=.1&propensity_score<=.9)]
n1<-sum(p$product_lecanemab);n0<-nrow(p)-n1;auc<-(sum(rank(p$propensity_score)[p$product_lecanemab==1])-n1*(n1+1)/2)/(n1*n0)
psdiag<-p[,.(n=.N,ps_min=min(propensity_score),ps_q1=quantile(propensity_score,.25),ps_median=median(propensity_score),ps_q3=quantile(propensity_score,.75),ps_max=max(propensity_score),common_support_n=sum(common_support_01_09),common_support_percent=100*mean(common_support_01_09),weight_sum=sum(overlap_weight),effective_sample_size=sum(overlap_weight)^2/sum(overlap_weight^2)),by=target_group][,auc:=auc]
write_table(psdiag,"faers_product_propensity_diagnostics.csv")
write_processed(p[,.(primaryid,target_group,propensity_score,overlap_weight,common_support_01_09)],"faers_product_propensity_scores.csv")
mm<-model.matrix(delete.response(terms(ps_formula)),data=p);mm<-mm[,colnames(mm)!="(Intercept)",drop=FALSE]
in_support<-p$common_support_01_09==1L
bal<-rbindlist(lapply(seq_len(ncol(mm)),function(j)data.table(covariate=colnames(mm)[j],smd_unweighted=smd_numeric(mm[,j],p$product_lecanemab),smd_common_support=smd_numeric(mm[in_support,j],p$product_lecanemab[in_support]),smd_overlap_weighted=smd_numeric(mm[,j],p$product_lecanemab,p$overlap_weight))))
write_table(bal,"faers_covariate_balance_smd.csv")

weighted_comp<-p[,.(weighted_n=sum(overlap_weight)),by=.(target_group,aria_phenotype4)][,weighted_probability:=weighted_n/sum(weighted_n),by=target_group]
support_comp<-p[common_support_01_09==1L,.(n=.N),by=.(target_group,aria_phenotype4)][,probability:=n/sum(n),by=target_group]
support_summary<-rbindlist(list(weighted_comp[,.(analysis="OVERLAP_WEIGHTED",target_group,aria_phenotype4,n=weighted_n,probability=weighted_probability)],support_comp[,.(analysis="COMMON_SUPPORT_0.1_0.9",target_group,aria_phenotype4,n,probability)]),fill=TRUE)
write_table(support_summary,"faers_common_support_and_overlap_sensitivity.csv")

# Common-support stage 1 uses mean bias reduction because the full MLE fails the >=10 outcome/df gate.
cs<-droplevels(p[common_support_01_09==1L])
cs_s1<-glm(stage1_formula,data=cs,family=binomial(),method=brglm2::brglmFit,type="AS_mean")
cs_typed<-droplevels(cs[aria_phenotype4!="UNSPECIFIED"]);cs_s2<-fit_multinom_safe(stage2_formula,cs_typed)
cs_prob<-rbind(std_binary(cs_s1,cs),std_stage2(cs_s2,cs_typed));cs_prob[,analysis:="COMMON_SUPPORT_0.1_0.9"]
write_table(cs_prob,"faers_common_support_two_stage_probabilities.csv")

# Stratified bootstrap refits the propensity model on every replicate before overlap weighting.
set.seed(V14_RANDOM_SEED+101L);ow_boot<-vector("list",reps);ow_ids<-split(seq_len(nrow(p)),p$target_group)
for(b in seq_len(reps)){
  idx<-unlist(lapply(ow_ids,function(ii)sample(ii,length(ii),replace=TRUE)),use.names=FALSE);zb<-p[idx]
  pf<-tryCatch(glm(ps_formula,data=zb,family=binomial()),error=function(e)NULL);if(is.null(pf))next
  zb[,ps_boot:=predict(pf,type="response")];zb[,ow_boot:=fifelse(product_lecanemab==1L,1-ps_boot,ps_boot)]
  ow_boot[[b]]<-zb[,.(weighted_n=sum(ow_boot)),by=.(target_group,aria_phenotype4)][,probability:=weighted_n/sum(weighted_n),by=target_group][,replicate:=b]
}
owb<-rbindlist(ow_boot,fill=TRUE);owci<-owb[,.(conf_low=quantile(probability,.025,na.rm=TRUE),conf_high=quantile(probability,.975,na.rm=TRUE),successful_replicates=uniqueN(replicate)),by=.(target_group,aria_phenotype4)]
owfinal<-merge(weighted_comp[,.(target_group,aria_phenotype4,probability=weighted_probability)],owci,by=c("target_group","aria_phenotype4"),all.x=TRUE)
write_table(owfinal,"faers_overlap_weighted_probabilities_bootstrap.csv")
write_processed(owb,"faers_overlap_weighted_bootstrap_replicates.csv")

# Restricted report-structure domains: full adjustment only where support allows.
restricted_specs<-list(
  US_ONLY=list(data=p[country_category=="US"],f1=update(stage1_formula,.~.-country_category),f2=update(stage2_formula,.~.-country_category),mode="FULL_ADJUSTED"),
  PER_ONLY=list(data=p[report_submission_type=="PERIODIC"],f1=update(stage1_formula,.~.-report_submission_type),f2=update(stage2_formula,.~.-report_submission_type),mode="FULL_ADJUSTED"),
  HCP_ONLY=list(data=p[reporter_category=="HCP"],f1=coding_typed~target_group+design_time_z,f2=aria_phenotype4~target_group+design_time_z,mode="COMPACT_PREDEFINED"),
  EXP_ONLY=list(data=p[report_submission_type=="EXPEDITED"],mode="DESCRIPTIVE_ONLY")
)
rest<-list();restdiag<-list()
for(nm in names(restricted_specs)){sp<-restricted_specs[[nm]];z<-droplevels(sp$data)
  if(sp$mode=="DESCRIPTIVE_ONLY"){rest[[nm]]<-z[,.(n=.N),by=.(target_group,aria_phenotype4)][,`:=`(domain=nm,analysis_mode=sp$mode,stage="DESCRIPTIVE",p_value=NA_real_)];next}
  s1<-glm(sp$f1,data=z,family=binomial());s1r<-glm(update(sp$f1,.~.-target_group),data=z,family=binomial());typed<-droplevels(z[aria_phenotype4!="UNSPECIFIED"]);s2<-fit_multinom_safe(sp$f2,typed);s2r<-fit_multinom_safe(update(sp$f2,.~.-target_group),typed)
  a<-glm_lrt(s1r,s1,paste(nm,"STAGE1"));b<-lr_compare(s2r,s2,paste(nm,"STAGE2"));rest[[nm]]<-rbind(a[,.(domain=nm,analysis_mode=sp$mode,stage="STAGE1_CODING_COMPLETENESS",n=nrow(z),p_value)],b[,.(domain=nm,analysis_mode=sp$mode,stage="STAGE2_TYPED_COMPOSITION",n=nrow(typed),p_value)],fill=TRUE)
  restdiag[[paste0(nm,"1")]]<-bin_diag(sp$f1,z,s1,paste0(nm,"_STAGE1"));restdiag[[paste0(nm,"2")]]<-multinom_diagnostics(sp$f2,typed,s2,paste0(nm,"_STAGE2"))
}
write_table(rbindlist(rest,fill=TRUE),"faers_restricted_domain_sensitivity.csv");write_table(rbindlist(restdiag,fill=TRUE),"faers_restricted_domain_diagnostics.csv")
log_message("Time-alignment analysis complete; bootstrap rows=",nrow(boot))
