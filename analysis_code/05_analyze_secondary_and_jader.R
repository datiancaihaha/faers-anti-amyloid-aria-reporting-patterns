source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]), winslash="/")), "00_utils.R"), encoding="UTF-8")
suppressPackageStartupMessages(library(logistf))

log_message("Analysing finalized PT domains, adjudicated seizure reports, anticoagulant definitions, FDA era, and JADER context")
faers<-fread(file.path(V14_ROOT,"data","processed","faers_aria_reporting_patterns_v1_4.csv"),encoding="UTF-8",na.strings=c("","NA"));faers[,`:=`(primaryid=as.character(primaryid),receipt_date=as.Date(receipt_date))]
jader<-fread(file.path(V14_ROOT,"data","processed","jader_aria_reporting_patterns_v1_4.csv"),encoding="UTF-8",na.strings=c("","NA"))

domain_vars<-c(
  "neurologic_symptom_strict","seizure_status_coreport","status_epilepticus_coreport",
  "symptom_proxy_strict","symptom_proxy_broad","broad_symptom_supportive_only",
  "infusion_or_broad_symptom_supportive_only","additional_hemorrhagic_or_cerebrovascular_pt_coreport",
  "ischemic_event_coreport","infusion_reaction_coreport","infusion_reaction_broad_proxy",
  "mixed_hemorrhagic_infarction_broad_cerebrovascular",
  "broad_cerebrovascular_supportive_not_acute_ischemia","broad_cerebrovascular_unspecified_supportive",
  "aria_h_related_supportive_not_additional","edema_mass_effect_supportive"
)
domain_counts<-melt(faers,id.vars=c("primaryid","target_group","aria_phenotype4"),measure.vars=domain_vars,variable.name="domain",value.name="present")[,.(events=sum(present),denominator=.N),by=.(target_group,aria_phenotype4,domain)][,percent:=safe_prop(events,denominator)]
write_table(domain_counts,"faers_aria_coreport_domain_counts_v1_4.csv")

# FDA communication era remains descriptive; finalized symptom and seizure definitions are used.
lec<-faers[target_group=="LECANEMAB"]
lec[,fda_era:=fcase(receipt_date<=as.Date("2025-06-30"),"PRE_THROUGH_2025Q2",receipt_date>=as.Date("2025-07-01")&receipt_date<=as.Date("2025-09-30"),"TRANSITION_2025Q3",receipt_date>=as.Date("2025-10-01"),"POST_2025Q4_TO_2026Q2",default="UNKNOWN")]
era_counts<-lec[,.(n=.N),by=.(fda_era,aria_phenotype4)][,denominator:=sum(n),by=fda_era][,percent:=safe_prop(n,denominator)][,c("wilson_low","wilson_high"):=as.list(100*wilson_interval(n,denominator)),by=.(fda_era,aria_phenotype4)]
era_support<-lec[,.(n=.N,typed=sum(coding_typed),symptom_strict=sum(symptom_proxy_strict),symptom_broad=sum(symptom_proxy_broad),seizure_unique=sum(seizure_status_coreport_deduplicated),tto_complete=sum(!is.na(tto_days)),tto_le30=sum(!is.na(tto_days)&tto_days>=0&tto_days<=30)),by=.(fda_era,report_submission_type)]
write_table(era_counts,"faers_lecanemab_fda_era_descriptive_counts.csv");write_table(era_support,"faers_lecanemab_fda_era_supporting_descriptives.csv")
write_table(data.table(model="ADJUSTED_MULTINOMIAL_FDA_ERA",status="DOWNGRADED_NOT_ESTIMATED",reason="Prespecified stability thresholds were not met; finalized v1.4 retains descriptive counts, Wilson intervals, and binary supporting information only."),"faers_lecanemab_fda_era_model_gate.csv")

exact_row<-function(x,label,outcome,population){
  tab<-table(factor(x$target_group,levels=c("DONANEMAB","LECANEMAB")),factor(x[[outcome]],levels=c(0,1)))
  ft<-fisher.test(tab)
  dci<-100*wilson_interval(tab[1,2],sum(tab[1,]));lci<-100*wilson_interval(tab[2,2],sum(tab[2,]))
  data.table(analysis=label,analysis_population=population,outcome=outcome,
    donanemab_events=tab[1,2],donanemab_total=sum(tab[1,]),donanemab_percent=safe_prop(tab[1,2],sum(tab[1,])),donanemab_wilson_low=dci[1],donanemab_wilson_high=dci[2],
    lecanemab_events=tab[2,2],lecanemab_total=sum(tab[2,]),lecanemab_percent=safe_prop(tab[2,2],sum(tab[2,])),lecanemab_wilson_low=lci[1],lecanemab_wilson_high=lci[2],
    conditional_exact_odds_ratio=unname(ft$estimate),exact_conf_low=ft$conf.int[1],exact_conf_high=ft$conf.int[2],fisher_two_sided_p_value=ft$p.value,
    exact_method="FISHER_CONDITIONAL_PRESPECIFIED",interpretation="REPORT_LEVEL_ASSOCIATION_ONLY")
}

firth_product<-function(x,label,outcome,population,adjust_time=FALSE){
  z<-copy(x);z[,`:=`(y__=as.integer(get(outcome)),product_lecanemab=as.integer(target_group=="LECANEMAB"))]
  if(adjust_time){s<-sd(z$design_time,na.rm=TRUE);if(!is.finite(s)||s==0)s<-1;z[,time_z__:=(design_time-mean(design_time,na.rm=TRUE))/s]}
  form<-if(adjust_time)y__~product_lecanemab+time_z__ else y__~product_lecanemab
  fit<-tryCatch(logistf(form,data=z,pl=TRUE),error=function(e)structure(list(error=conditionMessage(e)),class="v14_fit_error"))
  if(inherits(fit,"v14_fit_error"))return(data.table(analysis=label,analysis_population=population,outcome=outcome,model=if(adjust_time)"PRODUCT_PLUS_DESIGN_TIME_FIRTH"else"PRODUCT_ONLY_FIRTH",fit_status=paste0("ERROR: ",fit$error)))
  term<-"product_lecanemab";upper<-exp(unname(fit$ci.upper[[term]]))
  data.table(analysis=label,analysis_population=population,outcome=outcome,model=if(adjust_time)"PRODUCT_PLUS_DESIGN_TIME_FIRTH"else"PRODUCT_ONLY_FIRTH",fit_status="OK",events=sum(z$y__),slopes=if(adjust_time)2L else 1L,
    profile_penalized_report_odds_ratio=exp(unname(fit$coefficients[[term]])),profile_conf_low=exp(unname(fit$ci.lower[[term]])),profile_conf_high=upper,p_value_penalized_likelihood_ratio=unname(fit$prob[[term]]),
    precision_flag=fifelse(upper>100,"EXTREME_IMPRECISION","PROFILE_CI_REPORTED"),interpretation="EXPLORATORY_REPORTING_ASSOCIATION_ONLY")
}

# The adjudicated unique-report cohort is the finalized secondary definition; raw 57-report results are sensitivity analyses.
unique_faers<-faers[seizure_duplicate_sensitive_include==1L]
design_sets<-lapply(names(TIME_DESIGNS),function(d)select_time_design(unique_faers,d));names(design_sets)<-names(TIME_DESIGNS)
seiz_exact<-rbindlist(lapply(names(design_sets),function(d)exact_row(design_sets[[d]],paste0("TIME_",d),"seizure_status_coreport","ADJUDICATED_UNIQUE_REPORTS")))
full_design<-design_sets$FULL_AVAILABLE
restriction_sets<-list(FULL=full_design,US_ONLY=full_design[country_category=="US"],HCP_ONLY=full_design[reporter_category=="HCP"],PER_ONLY=full_design[report_submission_type=="PERIODIC"],EXP_ONLY=full_design[report_submission_type=="EXPEDITED"])
seiz_exact<-rbindlist(c(list(seiz_exact),lapply(names(restriction_sets),function(nm)exact_row(restriction_sets[[nm]],nm,"seizure_status_coreport","ADJUDICATED_UNIQUE_REPORTS"))),fill=TRUE)
raw_design_sets<-lapply(names(TIME_DESIGNS),function(d)select_time_design(faers,d));names(raw_design_sets)<-names(TIME_DESIGNS)
seiz_raw<-rbindlist(lapply(names(raw_design_sets),function(d)exact_row(raw_design_sets[[d]],paste0("TIME_",d),"seizure_status_coreport","RAW_REPORT_LEVEL_SENSITIVITY")))
write_table(rbind(seiz_exact,seiz_raw,fill=TRUE),"faers_seizure_reporting_associations.csv")

seiz_firth<-rbindlist(c(
  lapply(names(design_sets),function(d)firth_product(design_sets[[d]],paste0("TIME_",d),"seizure_status_coreport","ADJUDICATED_UNIQUE_REPORTS",FALSE)),
  lapply(names(design_sets),function(d)firth_product(design_sets[[d]],paste0("TIME_",d),"seizure_status_coreport","ADJUDICATED_UNIQUE_REPORTS",TRUE)),
  lapply(names(restriction_sets),function(nm)firth_product(restriction_sets[[nm]],nm,"seizure_status_coreport","ADJUDICATED_UNIQUE_REPORTS",FALSE)),
  lapply(names(restriction_sets),function(nm)firth_product(restriction_sets[[nm]],nm,"seizure_status_coreport","ADJUDICATED_UNIQUE_REPORTS",TRUE))
),fill=TRUE)
write_table(seiz_firth,"faers_seizure_minimal_firth_models.csv")

# Status epilepticus is completely separated and is not adjusted beyond product-only Firth.
status_sets<-c(design_sets,restriction_sets[c("US_ONLY","HCP_ONLY","PER_ONLY","EXP_ONLY")])
status_exact<-rbindlist(lapply(names(status_sets),function(nm)exact_row(status_sets[[nm]],nm,"status_epilepticus_coreport","ADJUDICATED_UNIQUE_REPORTS")))
write_table(status_exact,"faers_status_epilepticus_exact_descriptive.csv")
status_tab<-unique_faers[,.(events=sum(status_epilepticus_coreport),denominator=.N,regulatory_serious=sum(regulatory_serious*status_epilepticus_coreport),hard_outcome=sum(hard_clinical_outcome*status_epilepticus_coreport),hospitalization=sum(hospitalization_outcome*status_epilepticus_coreport),life_threatening=sum(life_threatening_outcome*status_epilepticus_coreport),death=sum(death_outcome_v14*status_epilepticus_coreport)),by=target_group]
write_table(status_tab,"faers_status_epilepticus_outcomes.csv")
status_firth<-firth_product(full_design,"FULL_AVAILABLE","status_epilepticus_coreport","ADJUDICATED_UNIQUE_REPORTS",FALSE)
status_firth[,interpretation:="COMPLETE_SEPARATION; EXTREME_IMPRECISION; SUPPORTING REPORT-LEVEL ANALYSIS ONLY"]
write_table(status_firth,"faers_status_epilepticus_minimal_firth.csv")

# Anticoagulant exposure: five definite reports are the finalized exploratory definition;
# seven provisional reports enter classification sensitivity only; two excluded reports never enter exposed or control groups.
faers[,h_involving:=as.integer(aria_phenotype4%chin%c("H_ONLY","E_PLUS_H"))]
control_ids<-faers[any_antiplatelet==0L & any_anticoagulant==0L & any_thrombolytic==0L,primaryid]
anti_definitions<-list(
  DEFINITE_PRIMARY_EXPOSURE=list(ids=faers[anticoagulant_definite_primary_exposure==1L,primaryid],interpretation="FINALIZED_EXPLORATORY_DEFINITION"),
  DEFINITE_PLUS_PROVISIONAL_SENSITIVITY=list(ids=faers[anticoagulant_definite_or_provisional_exposure==1L,primaryid],interpretation="PROVISIONAL_EXPOSURE_INCLUDED_SENSITIVITY_ONLY")
)
anti_endpoints<-c("regulatory_serious","hard_clinical_outcome","hospitalization_outcome","life_threatening_outcome","death_outcome_v14","h_involving","additional_hemorrhagic_or_cerebrovascular_pt_coreport")
anti_exact<-list();anti_firth<-list();anti_product<-list();ak<-0L
for(def in names(anti_definitions)){
  ids<-anti_definitions[[def]]$ids;z<-faers[primaryid%chin%c(control_ids,ids)];z[,exposure__:=as.integer(primaryid%chin%ids)]
  prodtab<-table(factor(z$target_group,levels=c("DONANEMAB","LECANEMAB")),factor(z$exposure__,levels=c(0,1)));pft<-fisher.test(prodtab)
  anti_product[[def]]<-data.table(exposure_definition=def,donanemab_exposed=prodtab[1,2],donanemab_total=782L,lecanemab_exposed=prodtab[2,2],lecanemab_total=788L,fisher_two_sided_p_value=pft$p.value,interpretation=anti_definitions[[def]]$interpretation)
  for(endpoint in anti_endpoints){
    dat<-z
    tab<-table(factor(dat$exposure__,levels=c(0,1)),factor(dat[[endpoint]],levels=c(0,1)));ft<-fisher.test(tab);eci<-100*wilson_interval(tab[2,2],sum(tab[2,]));ak<-ak+1L
    anti_exact[[ak]]<-data.table(exposure_definition=def,endpoint=endpoint,control_nonevent=tab[1,1],control_event=tab[1,2],exposed_nonevent=tab[2,1],exposed_event=tab[2,2],exposed_total=sum(tab[2,]),exposed_percent=safe_prop(tab[2,2],sum(tab[2,])),exposed_wilson_low=eci[1],exposed_wilson_high=eci[2],conditional_exact_odds_ratio=unname(ft$estimate),exact_conf_low=ft$conf.int[1],exact_conf_high=ft$conf.int[2],fisher_two_sided_p_value=ft$p.value,interpretation=anti_definitions[[def]]$interpretation)
    if(tab[2,2]==0L || tab[2,1]==0L){anti_firth[[ak]]<-data.table(exposure_definition=def,endpoint=endpoint,model="PRODUCT_ADJUSTED_FIRTH",fit_status="NOT_ESTIMATED_ZERO_EXPOSED_EVENT_OR_NONEVENT",interpretation=anti_definitions[[def]]$interpretation);next}
    dat[,product_lecanemab:=as.integer(target_group=="LECANEMAB")]
    fit<-tryCatch(logistf(as.formula(paste0(endpoint,"~exposure__+product_lecanemab")),data=dat,pl=TRUE),error=function(e)structure(list(error=conditionMessage(e)),class="v14_fit_error"))
    if(inherits(fit,"v14_fit_error")){anti_firth[[ak]]<-data.table(exposure_definition=def,endpoint=endpoint,model="PRODUCT_ADJUSTED_FIRTH",fit_status=paste0("ERROR: ",fit$error),interpretation=anti_definitions[[def]]$interpretation)}else{
      term<-"exposure__";upper<-exp(unname(fit$ci.upper[[term]]));anti_firth[[ak]]<-data.table(exposure_definition=def,endpoint=endpoint,model="PRODUCT_ADJUSTED_FIRTH",fit_status="OK",profile_penalized_report_odds_ratio=exp(unname(fit$coefficients[[term]])),profile_conf_low=exp(unname(fit$ci.lower[[term]])),profile_conf_high=upper,p_value_penalized_likelihood_ratio=unname(fit$prob[[term]]),precision_flag=fifelse(upper>100,"EXTREME_IMPRECISION","PROFILE_CI_REPORTED"),interpretation=anti_definitions[[def]]$interpretation)
    }
  }
}
write_table(rbindlist(anti_product,fill=TRUE),"faers_anticoagulant_product_distribution.csv")
write_table(rbindlist(anti_exact,fill=TRUE),"faers_anticoagulant_adjudicated_exact_tables.csv")
write_table(rbindlist(anti_firth,fill=TRUE),"faers_anticoagulant_adjudicated_minimal_firth.csv")
write_table(data.table(exposure_definition=c("DEFINITE_PRIMARY_EXPOSURE","DEFINITE_PLUS_PROVISIONAL_SENSITIVITY"),exposed_reports=c(5L,12L),control_reports=c(length(control_ids),length(control_ids)),effect_model_scope="NO_STRATIFIED_OR_INTERACTION_MODELS",causal_interpretation="PROHIBITED"),"faers_anticoagulant_model_gate.csv")

# JADER is external contextualization, never validation or replication.
jcounts<-jader[,.(n=.N),by=.(target_group,report_source_context,aria_phenotype4)][,denominator:=sum(n),by=.(target_group,report_source_context)][,percent:=safe_prop(n,denominator)][,c("wilson_low","wilson_high"):=as.list(100*wilson_interval(n,denominator)),by=.(target_group,report_source_context,aria_phenotype4)]
joverall<-jader[,.(n=.N),by=.(target_group,aria_phenotype4)][,denominator:=sum(n),by=target_group][,percent:=safe_prop(n,denominator)][,c("wilson_low","wilson_high"):=as.list(100*wilson_interval(n,denominator)),by=.(target_group,aria_phenotype4)]
jcollapsed<-jader[,.(n=.N),by=.(target_group,report_source_context,collapsed=fcase(aria_phenotype4=="E_PLUS_H","MIXED_E_PLUS_H",aria_phenotype4%chin%c("E_ONLY","H_ONLY"),"SINGLE_TYPED",default="UNSPECIFIED"))]
jseiz<-jader[,.(events=sum(seizure_status_coreport),denominator=.N,percent=100*mean(seizure_status_coreport)),by=.(target_group,report_source_context)]
write_table(jcounts,"jader_aria_reporting_patterns_by_source_wilson.csv");write_table(joverall,"jader_aria_reporting_patterns_overall_wilson.csv");write_table(jcollapsed,"jader_collapsed_reporting_patterns.csv");write_table(jseiz,"jader_seizure_contextualization_v1_4.csv")
write_table(data.table(analysis="JADER",role="EXTERNAL_CONTEXTUALIZATION",cross_database_pooling="PROHIBITED",cross_database_standardization="PROHIBITED",validation_claim="PROHIBITED",reason="Small ARIA counts and strong study-related/spontaneous source imbalance"),"jader_contextualization_gate.csv")
log_message("Finalized secondary/JADER analysis complete")
