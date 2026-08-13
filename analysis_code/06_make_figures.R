source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]), winslash="/")), "00_utils.R"), encoding="UTF-8")
suppressPackageStartupMessages({library(ggplot2);library(scales);library(patchwork);library(ggalluvial)})

log_message("Rendering three candidate figure systems and final main/supplement figures")
figdir<-file.path(V14_ROOT,"results","figures");canddir<-file.path(figdir,"candidates")
pal<-c(DONANEMAB="#0072B2",LECANEMAB="#D55E00");ph_pal<-c(E_ONLY="#56B4E9",H_ONLY="#E69F00",E_PLUS_H="#009E73",UNSPECIFIED="#999999")
theme_pub<-theme_classic(base_size=9)+theme(legend.position="bottom",plot.title=element_text(face="bold",size=10),plot.caption=element_text(hjust=0,size=7),axis.text.x=element_text(angle=25,hjust=1))
wrap_caption<-function(x,width=115)paste(strwrap(x,width=width),collapse="\n")
save_pair<-function(p,name,w=180,h=125,dir=figdir){ggsave(file.path(dir,paste0(name,".png")),p,width=w,height=h,units="mm",dpi=350,bg="white");dev<-if(capabilities("cairo"))cairo_pdf else "pdf";ggsave(file.path(dir,paste0(name,".pdf")),p,width=w,height=h,units="mm",device=dev,bg="white")}

cnt<-fread(file.path(V14_ROOT,"results","tables","faers_time_alignment_design_counts.csv"));cnt[,aria_phenotype4:=factor(aria_phenotype4,levels=c("E_ONLY","H_ONLY","E_PLUS_H","UNSPECIFIED"))]
probs<-fread(file.path(V14_ROOT,"results","tables","faers_two_stage_standardized_probabilities.csv"));probs[,design_id:=factor(design_id,levels=names(TIME_DESIGNS))]
design_labels<-c(ACCELERATED_APPROVAL="Accelerated Q0-Q7",TRADITIONAL_ACCESS="Traditional/access Q0-Q7",COMMON_CALENDAR="Common calendar",FULL_AVAILABLE="Full available")
endpoint_labels<-c(TYPED_VS_UNSPECIFIED="Typed vs unspecified",E_ONLY_AMONG_TYPED="E-only among typed",H_ONLY_AMONG_TYPED="H-only among typed",E_PLUS_H_AMONG_TYPED="E+H among typed")

# Candidate 1: observed composition, candidate 2: standardized point/difference, candidate 3: alluvial-style architecture.
p_obs<-ggplot(cnt,aes(target_group,percent,fill=aria_phenotype4))+geom_col(width=.72)+facet_wrap(~design_id,nrow=1)+scale_fill_manual(values=ph_pal)+labs(title="Candidate A: observed ARIA reporting-pattern composition",x=NULL,y="Observed proportion (%)",fill="Reporting pattern",caption="Panel denominators differ by time-alignment design; these are report-sample proportions, not clinical risks.")+theme_pub
save_pair(p_obs,"candidate_A_observed_composition",190,90,canddir)

p_std<-ggplot(probs,aes(probability_difference_lecanemab_minus_donanemab,endpoint,colour=design_id))+geom_vline(xintercept=0,linetype=2,colour="grey55")+geom_errorbar(aes(xmin=difference_conf_low,xmax=difference_conf_high),orientation="y",width=.15,position=position_dodge(width=.55))+geom_point(position=position_dodge(width=.55),size=2)+scale_x_continuous(labels=label_percent(accuracy=1))+scale_y_discrete(labels=endpoint_labels)+scale_colour_discrete(labels=design_labels)+guides(colour=guide_legend(nrow=2,byrow=TRUE))+labs(title="Candidate B: standardized report-probability differences",x="Lecanemab minus donanemab",y=NULL,colour="Time design",caption=wrap_caption("Case-bootstrap 95% CIs. Differences are conditional report-sample contrasts, not risk differences."))+theme_pub
save_pair(p_std,"candidate_B_standardized_differences",180,105,canddir)

flowdat<-cnt[,.(n=sum(n)),by=.(design_id,target_group,aria_phenotype4)]
p_flow<-ggplot(flowdat,aes(x=target_group,y=n,fill=aria_phenotype4))+geom_col(position="fill",width=.65)+facet_grid(.~design_id,scales="free_x",space="free_x")+scale_y_continuous(labels=label_percent())+scale_fill_manual(values=ph_pal)+labs(title="Candidate C: source-to-pattern architecture",x="Product",y="Within-product share",fill="Reporting pattern",caption="Static conservation-preserving alternative to an alluvial diagram; n is retained in the underlying table.")+theme_pub
save_pair(p_flow,"candidate_C_flow_architecture",190,90,canddir)

# Figure 1: dual-database flow and source structure.
faers<-fread(file.path(V14_ROOT,"data","processed","faers_aria_reporting_patterns_v1_4.csv"));jader<-fread(file.path(V14_ROOT,"data","processed","jader_aria_reporting_patterns_v1_4.csv"))
faers_base<-fread(file.path(V14_ROOT,"data","source_snapshot","faers_analysis_v1_1_frozen.csv"));jader_base<-fread(file.path(V14_ROOT,"data","source_snapshot","jader_analysis_v1_1_frozen.csv"))
flow_cohort<-rbind(
  faers_base[target_group%chin%c("DONANEMAB","LECANEMAB"),.(n=.N),by=.(target_group,aria_status=fifelse(aria_any==1L,"Strict ARIA","Other reports"))][,database:="FAERS/AEMS"],
  jader_base[target_group%chin%c("DONANEMAB","LECANEMAB"),.(n=.N),by=.(target_group,aria_status=fifelse(aria_any==1L,"Strict ARIA","Other reports"))][,database:="JADER"],fill=TRUE)
write_table(flow_cohort,"dual_database_flow_counts.csv")
flow_cohort[,product_display:=factor(target_group,levels=c("DONANEMAB","LECANEMAB"),labels=c("Donanemab","Lecanemab"))]
p1a<-ggplot(flow_cohort,aes(axis1=product_display,axis2=aria_status,y=n))+geom_alluvium(aes(fill=product_display),width=.26,alpha=.72)+geom_stratum(width=.26,fill="grey95",colour="grey35")+geom_text(stat="stratum",aes(label=after_stat(stratum)),size=2.1)+scale_x_discrete(limits=c("Product","Report set"),expand=c(.12,.12))+scale_fill_manual(values=c(Donanemab="#0072B2",Lecanemab="#D55E00"))+facet_wrap(~database,scales="free_y")+labs(title="Report flow",x=NULL,y="Reports",fill="Product")+theme_pub+theme(axis.text.x=element_text(angle=0),legend.position="none")
flow<-rbind(faers[,.(n=.N),by=.(target_group,source=report_submission_type)][,database:="FAERS/AEMS"],jader[,.(n=.N),by=.(target_group,source=report_source_context)][,database:="JADER"],fill=TRUE)
flow[,source:=factor(source)];p1b<-ggplot(flow,aes(source,n,fill=target_group))+geom_col(position="dodge")+facet_wrap(~database,scales="free_x")+geom_text(aes(label=n),position=position_dodge(.9),vjust=-.25,size=2.5)+scale_fill_manual(values=pal,labels=c(DONANEMAB="Donanemab",LECANEMAB="Lecanemab"))+labs(title="Strict-ARIA report structure",x="Report structure",y="Strict-ARIA reports",fill="Product")+theme_pub+theme(axis.text.x=element_text(angle=35,hjust=1))
p1<-(p1a/p1b)+plot_annotation(tag_levels="A",caption=wrap_caption("FAERS submission type is not a complete report-source field. JADER study-related reports are not necessarily randomized trials."))
save_pair(p1,"figure_1_dual_database_flow_source_structure",183,160)

# Figure 2: observed all cohort vs standardized accelerated Q0-Q7, clearly separated denominators.
fullobs<-cnt[design_id=="FULL_AVAILABLE"];pa<-ggplot(fullobs,aes(target_group,percent,fill=aria_phenotype4))+geom_col()+scale_fill_manual(values=ph_pal,labels=c(E_ONLY="E-only",H_ONLY="H-only",E_PLUS_H="E+H",UNSPECIFIED="Unspecified"))+labs(title="Observed full cohort (n=1,570)",x=NULL,y="Observed proportion (%)",fill="Reporting pattern")+theme_pub+theme(axis.text.x=element_text(angle=0))
stdacc<-probs[design_id=="ACCELERATED_APPROVAL" & endpoint!="TYPED_VS_UNSPECIFIED"]
stdacc<-rbind(stdacc[,.(target_group="DONANEMAB",endpoint,probability=DONANEMAB,conf_low=donanemab_conf_low,conf_high=donanemab_conf_high)],stdacc[,.(target_group="LECANEMAB",endpoint,probability=LECANEMAB,conf_low=lecanemab_conf_low,conf_high=lecanemab_conf_high)])
pb<-ggplot(stdacc,aes(target_group,probability,fill=endpoint))+geom_col(position="dodge")+geom_errorbar(aes(ymin=conf_low,ymax=conf_high),position=position_dodge(.9),width=.2)+scale_y_continuous(labels=label_percent())+scale_fill_discrete(labels=endpoint_labels)+labs(title="Standardized among typed, accelerated Q0-Q7 (n=883)",x=NULL,y="Standardized report probability",fill="Typed pattern")+theme_pub+theme(axis.text.x=element_text(angle=0))
fig2<-(pa/pb)+plot_annotation(tag_levels="A",caption=wrap_caption("Different panels use different estimands and denominators; neither panel estimates treated-population risk."))
save_pair(fig2,"figure_2_observed_and_standardized_composition",150,160)

# Figure 3: highest-value time-alignment sensitivity display, no pooling.
fig3<-p_std+labs(title="Time-alignment and outcome-definition sensitivity")
save_pair(fig3,"figure_3_time_alignment_sensitivity",183,115)

# Figure 4: adjudicated unique-report analysis, with the raw full-cohort estimate shown as a sensitivity check.
seiz<-fread(file.path(V14_ROOT,"results","tables","faers_seizure_reporting_associations.csv"))
seiz<-seiz[(analysis_population=="ADJUDICATED_UNIQUE_REPORTS" & analysis%chin%c("FULL","US_ONLY","HCP_ONLY","PER_ONLY","EXP_ONLY")) | (analysis_population=="RAW_REPORT_LEVEL_SENSITIVITY" & analysis=="TIME_FULL_AVAILABLE")]
seiz[analysis_population=="RAW_REPORT_LEVEL_SENSITIVITY",analysis:="FULL_RAW_SENSITIVITY"]
seiz[,analysis:=factor(analysis,levels=rev(c("FULL","FULL_RAW_SENSITIVITY","US_ONLY","HCP_ONLY","PER_ONLY","EXP_ONLY")))]
p4<-ggplot(seiz,aes(conditional_exact_odds_ratio,analysis,shape=analysis_population))+geom_vline(xintercept=1,linetype=2,colour="grey55")+geom_errorbar(aes(xmin=exact_conf_low,xmax=exact_conf_high),orientation="y",width=.16)+geom_point(size=2,colour="#7A0177")+scale_x_log10()+scale_y_discrete(labels=c(FULL="Full cohort, adjudicated unique",FULL_RAW_SENSITIVITY="Full cohort, raw sensitivity",US_ONLY="US only",HCP_ONLY="HCP only",PER_ONLY="Periodic only",EXP_ONLY="Expedited only"))+scale_shape_manual(values=c(ADJUDICATED_UNIQUE_REPORTS=16,RAW_REPORT_LEVEL_SENSITIVITY=1),labels=c(ADJUDICATED_UNIQUE_REPORTS="Adjudicated unique reports",RAW_REPORT_LEVEL_SENSITIVITY="Raw report sensitivity"))+labs(title="Seizure/status PT co-reporting across report structures",x="Conditional Fisher odds ratio (log scale)",y=NULL,shape=NULL,caption=wrap_caption("The finalized secondary definition excludes one adjudicated duplicate report (56 events among 1,569 unique reports); the raw 57-report result is sensitivity analysis. HCP and submission strata show reporting-structure dependence. No causal inference.",width=105))+theme_pub+theme(plot.margin=margin(6,8,8,6))
save_pair(p4,"figure_4_common_and_sparse_secondary_outcomes",183,125)

# Figure 5: finalized seizure cases by ARIA reporting pattern and serious outcome.
sc<-fread(file.path(V14_ROOT,"data","processed","faers_aria_reporting_patterns_v1_4.csv"))[seizure_status_coreport==1L & seizure_duplicate_sensitive_include==1L]
sd<-melt(sc,id.vars=c("primaryid","target_group","aria_phenotype4"),measure.vars=c("hospitalization_outcome","life_threatening_outcome","death_outcome_v14"),variable.name="outcome",value.name="present")[present==1L,.(n=uniqueN(primaryid)),by=.(target_group,aria_phenotype4,outcome)]
p5<-ggplot(sd,aes(aria_phenotype4,n,fill=outcome))+geom_col(position="dodge")+facet_wrap(~target_group)+geom_text(aes(label=n),position=position_dodge(.9),vjust=-.25,size=2.4)+scale_fill_manual(values=c(hospitalization_outcome="#F8766D",life_threatening_outcome="#00BA38",death_outcome_v14="#619CFF"),labels=c(hospitalization_outcome="Hospitalization",life_threatening_outcome="Life-threatening",death_outcome_v14="Death"))+labs(title="Adjudicated-unique seizure/status co-report cases",x="ARIA reporting pattern",y="Unique reports",fill="Co-reported outcome",caption=wrap_caption("56 strict seizure/status PT co-report cases after excluding one report adjudicated as a duplicate. The raw 57-report analysis is retained as sensitivity analysis.",width=105))+theme_pub+theme(plot.margin=margin(6,8,8,6))
save_pair(p5,"figure_5_seizure_case_audit",183,130)

# Supplement: PS overlap, Love plot, FDA descriptive, JADER composition.
ps<-fread(file.path(V14_ROOT,"data","processed","faers_product_propensity_scores.csv"));pp<-ggplot(ps,aes(propensity_score,colour=target_group,fill=target_group))+geom_density(alpha=.18,adjust=1)+geom_vline(xintercept=c(.1,.9),linetype=2)+scale_colour_manual(values=pal,name="Product",labels=c(DONANEMAB="Donanemab",LECANEMAB="Lecanemab"))+scale_fill_manual(values=pal,name="Product",labels=c(DONANEMAB="Donanemab",LECANEMAB="Lecanemab"))+labs(title="Product-propensity overlap (accelerated Q0-Q7)",x="Estimated product propensity",y="Density",caption=wrap_caption("n=1,081; AUC=0.878. Lines mark 0.10-0.90 support; 643 reports retained. Density curves show all reports."))+theme_pub
save_pair(pp,"supplement_figure_propensity_overlap",150,100)
bal<-fread(file.path(V14_ROOT,"results","tables","faers_covariate_balance_smd.csv"));bl<-melt(bal,id.vars="covariate",measure.vars=c("smd_unweighted","smd_common_support","smd_overlap_weighted"),variable.name="analysis",value.name="smd");pl<-ggplot(bl,aes(abs(smd),reorder(covariate,abs(smd)),colour=analysis))+geom_vline(xintercept=.1,linetype=2)+geom_point()+labs(title="Covariate balance",x="Absolute standardized mean difference",y=NULL,caption="Support restriction does not guarantee balance; overlap weighting targets the overlap population and balances included model terms.")+theme_pub
save_pair(pl,"supplement_figure_covariate_balance_love",170,125)
era<-fread(file.path(V14_ROOT,"results","tables","faers_lecanemab_fda_era_descriptive_counts.csv"));pe<-ggplot(era,aes(fda_era,percent,fill=aria_phenotype4))+geom_col()+scale_fill_manual(values=ph_pal)+labs(title="Lecanemab reports around the FDA communication era",x=NULL,y="Observed proportion (%)",caption="Descriptive only; transition quarter retained as a separate stratum. No policy-effect, DID, or ITS claim.")+theme_pub
save_pair(pe,"supplement_figure_fda_era_descriptive",160,105)

manifest<-data.table(figure=c("figure_1_dual_database_flow_source_structure","figure_2_observed_and_standardized_composition","figure_3_time_alignment_sensitivity","figure_4_common_and_sparse_secondary_outcomes","figure_5_seizure_case_audit","supplement_figure_propensity_overlap","supplement_figure_covariate_balance_love","supplement_figure_fda_era_descriptive"),role=c(rep("MAIN",5),rep("SUPPLEMENT",3)),interpretation=c("Flow/source structure","Observed vs standardized with different denominators","Primary design sensitivity","Adjudicated-unique seizure analysis with raw sensitivity","Adjudicated-unique seizure case summary","Common support diagnostic","Balance diagnostic","Descriptive regulatory-era context"))
write_table(manifest,"figure_manifest.csv")
log_message("Figure rendering complete")
