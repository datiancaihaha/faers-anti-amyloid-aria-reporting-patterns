suppressPackageStartupMessages(library(data.table))

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]), winslash="/")), "..", "config", "runtime_config.R"), encoding="UTF-8")

log_message <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(..., collapse = "")))
  flush.console()
}

normalize_text <- function(x) toupper(trimws(fifelse(is.na(x), "", as.character(x))))

quarter_number <- function(q) {
  q <- toupper(as.character(q))
  suppressWarnings(as.integer(substr(q, 1L, 4L))) * 4L +
    suppressWarnings(as.integer(sub(".*Q", "", q)))
}

parse_exact_date <- function(x) {
  raw <- gsub("[^0-9]", "", fifelse(is.na(x), "", as.character(x)))
  out <- as.Date(rep(NA_character_, length(raw)))
  exact <- nchar(raw) == 8L
  out[exact] <- as.Date(raw[exact], format = "%Y%m%d")
  out
}

get_faers_quarter_dirs <- function() {
  dirs <- list.dirs(FAERS_RAW_ROOT, recursive = FALSE, full.names = TRUE)
  labels <- sub(".*([0-9]{4}Q[1-4]).*", "\\1", toupper(basename(dirs)), perl = TRUE)
  keep <- grepl("^[0-9]{4}Q[1-4]$", labels) & quarter_number(labels) >= quarter_number(FAERS_START) &
    quarter_number(labels) <= quarter_number(FAERS_END)
  ans <- data.table(path = dirs[keep], quarter = labels[keep]); setorder(ans, quarter)
  expected <- quarter_number(FAERS_END) - quarter_number(FAERS_START) + 1L
  if (nrow(ans) != expected) stop("Expected ", expected, " FAERS quarters; found ", nrow(ans))
  ans
}

find_faers_file <- function(qdir, prefix, required = TRUE) {
  hits <- list.files(qdir, recursive = TRUE, full.names = TRUE)
  hits <- hits[grepl(paste0("^", prefix, "[0-9]{2}Q[1-4]\\.txt$"), basename(hits), ignore.case = TRUE)]
  if (length(hits) == 1L) return(hits[[1L]])
  if (!required && length(hits) == 0L) return(NA_character_)
  stop("Expected one ", prefix, " file under ", qdir, "; found ", length(hits))
}

read_faers <- function(file, select = NULL) fread(
  file, sep = "$", header = TRUE, select = select, colClasses = "character", quote = "",
  fill = TRUE, strip.white = TRUE, na.strings = c("", "NA", "NULL"),
  showProgress = FALSE, encoding = "UTF-8"
)

write_table <- function(x, name) {
  path <- file.path(V14_ROOT, "results", "tables", name)
  fwrite(as.data.table(x), path, bom = TRUE, na = ""); invisible(path)
}
write_processed <- function(x, name) {
  path <- file.path(V14_ROOT, "data", "processed", name)
  fwrite(as.data.table(x), path, bom = TRUE, na = ""); invisible(path)
}
write_audit <- function(x, name) {
  path <- file.path(V14_ROOT, "data", "audit", name)
  fwrite(as.data.table(x), path, bom = TRUE, na = ""); invisible(path)
}

safe_prop <- function(n, d) fifelse(d > 0L, 100 * n / d, NA_real_)
term_hit <- function(pt, dictionary) normalize_text(pt) %chin% normalize_text(dictionary)
split_codes <- function(x) unique(Filter(nzchar, trimws(unlist(strsplit(fifelse(is.na(x), "", x), "\\|")))))
has_outcome_code <- function(x, codes) vapply(x, function(z) any(split_codes(z) %chin% codes), logical(1L))

wilson_interval <- function(events, total, conf.level = 0.95) {
  if (is.na(total) || total <= 0L) return(c(NA_real_, NA_real_))
  z <- qnorm(1 - (1 - conf.level) / 2); p <- events / total; den <- 1 + z^2 / total
  ctr <- (p + z^2 / (2 * total)) / den
  half <- z * sqrt(p * (1 - p) / total + z^2 / (4 * total^2)) / den
  c(max(0, ctr-half), min(1, ctr+half))
}

select_time_design <- function(x, design) {
  z <- copy(x); z[, design_id := design]
  if (design %in% c("ACCELERATED_APPROVAL", "TRADITIONAL_ACCESS")) {
    d <- TIME_DESIGNS[[design]]
    z[, design_time := quarter_number(quarter) - quarter_number(unname(d$anchors[target_group]))]
    z <- z[design_time %between% c(d$lower, d$upper)]
  } else if (design == "COMMON_CALENDAR") {
    d <- TIME_DESIGNS[[design]]
    z <- z[quarter_number(quarter) %between% c(quarter_number(d$start), quarter_number(d$end))]
    z[, design_time := quarter_number(quarter) - quarter_number(d$start)]
  } else if (design == "FULL_AVAILABLE") {
    anchors <- TIME_DESIGNS$ACCELERATED_APPROVAL$anchors
    z[, design_time := quarter_number(quarter) - quarter_number(unname(anchors[target_group]))]
  } else stop("Unknown design: ", design)
  z[]
}

prepare_model_data <- function(x) {
  z <- copy(x)
  z[, aria_phenotype4 := factor(aria_phenotype4, levels=c("E_ONLY","H_ONLY","E_PLUS_H","UNSPECIFIED"))]
  z[, target_group := factor(target_group, levels=c("DONANEMAB","LECANEMAB"))]
  z[, report_submission_type := factor(report_submission_type, levels=c("PERIODIC","EXPEDITED","DIRECT","5DAY","30DAY","OTHER_UNKNOWN"))]
  z[, age_category := factor(age_category, levels=c("75_84","65_74","GE85","LT65","UNKNOWN"))]
  z[, sex_category := factor(sex_category, levels=c("FEMALE","MALE","OTHER_UNKNOWN"))]
  z[, reporter_category := factor(reporter_category, levels=c("HCP","NON_HCP","UNKNOWN"))]
  z[, country_category := factor(country_category, levels=c("US","NON_US","UNKNOWN"))]
  z[, other_concomitant_count_category := factor(other_concomitant_count_category, levels=c("0","1_4","GE5"))]
  factor_cols <- c("aria_phenotype4","target_group","report_submission_type","age_category","sex_category","reporter_category","country_category","other_concomitant_count_category")
  z[, (factor_cols) := lapply(.SD, droplevels), .SDcols=factor_cols]
  s <- sd(z$design_time, na.rm=TRUE); if(!is.finite(s)||s==0) s<-1
  z[, design_time_z := (design_time-mean(design_time,na.rm=TRUE))/s]
  z[]
}

fit_multinom_safe <- function(formula, data, weights = NULL, hess = TRUE) tryCatch(
  if (is.null(weights)) {
    nnet::multinom(formula, data=data, trace=FALSE, Hess=hess, maxit=1000L, MaxNWts=50000L)
  } else {
    nnet::multinom(formula, data=data, weights=weights, trace=FALSE, Hess=hess, maxit=1000L, MaxNWts=50000L)
  },
  error=function(e) structure(list(error=conditionMessage(e)), class="v14_fit_error")
)
is_fit_error <- function(x) inherits(x,"v14_fit_error")

lr_compare <- function(reduced, full, test_name) {
  if(is_fit_error(reduced)||is_fit_error(full)) return(data.table(test=test_name,status="FIT_ERROR",p_value=NA_real_))
  ll0<-as.numeric(logLik(reduced)); ll1<-as.numeric(logLik(full)); df<-attr(logLik(full),"df")-attr(logLik(reduced),"df")
  data.table(test=test_name,status="OK",loglik_reduced=ll0,loglik_full=ll1,df=df,
             likelihood_ratio_chisq=2*(ll1-ll0),p_value=pchisq(2*(ll1-ll0),df,lower.tail=FALSE))
}

multinom_diagnostics <- function(formula, data, fit, model) {
  x<-model.matrix(delete.response(terms(formula)),data=data); cats<-table(data$aria_phenotype4)
  b<-if(is_fit_error(fit)) NA_real_ else as.numeric(coef(fit)); se<-if(is_fit_error(fit)) NA_real_ else as.numeric(summary(fit)$standard.errors)
  data.table(model=model,n=nrow(data),minimum_category_n=min(cats),effective_df_per_logit=ncol(x),
    minimum_category_per_df=min(cats)/ncol(x),design_columns=ncol(x),design_rank=qr(x)$rank,
    condition_number=kappa(x,exact=FALSE),convergence_code=if(is_fit_error(fit)) NA_integer_ else fit$convergence,
    max_abs_beta=if(all(is.na(b))) NA_real_ else max(abs(b),na.rm=TRUE),
    max_standard_error=if(all(is.na(se))) NA_real_ else max(se,na.rm=TRUE),
    stable=(!is_fit_error(fit)&&qr(x)$rank==ncol(x)&&kappa(x,exact=FALSE)<30&&min(cats)/ncol(x)>=10&&max(abs(b),na.rm=TRUE)<=5&&max(se,na.rm=TRUE)<=2))
}

standardized_probs <- function(fit, reference_data) {
  stopifnot(!is_fit_error(fit)); lev<-levels(reference_data$target_group); out<-lapply(lev,function(drug){
    nd<-copy(reference_data); nd[,target_group:=factor(drug,levels=lev)]
    pr<-as.data.table(predict(fit,newdata=nd,type="probs")); pr<-pr[,c("E_ONLY","H_ONLY","E_PLUS_H","UNSPECIFIED"),with=FALSE]
    data.table(target_group=drug,aria_phenotype4=names(pr),standardized_report_probability=as.numeric(colMeans(pr)))
  }); rbindlist(out)
}

smd_numeric <- function(x,g,w=rep(1,length(x))) {
  ok<-is.finite(x)&is.finite(w); x<-x[ok];g<-g[ok];w<-w[ok]
  wm<-function(k) weighted.mean(x[g==k],w[g==k]); wv<-function(k){v<-x[g==k];ww<-w[g==k];sum(ww*(v-wm(k))^2)/sum(ww)}
  (wm(1)-wm(0))/sqrt((wv(1)+wv(0))/2)
}

as_hcp <- function(x) x == "HCP"
as_us <- function(x) x == "US"
