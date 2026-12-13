args=commandArgs(TRUE)
stopifnot(length(args)==3L)
df_out=read.delim(args[1])
matched=read.delim(args[2])
fg_tca=subset(df_out,engine=="fgsea" & strategy=="TCA_Z_NNLS")
fg_tca=merge(fg_tca,matched,by=c("cohort","compartment"),all.x=TRUE)
stopifnot(all(abs(fg_tca$wuse_cor-fg_tca$r)<1e-10),all(abs(fg_tca$wuse_mae-fg_tca$mae)<1e-10))
fg_tca$matched_guard=fg_tca$matched
eval_rule <- function(sub_df, flag_vec, rule_name, truth_free) {
  fail <- sub_df$rho < 0.5
  n_tot <- nrow(sub_df)
  n_fail <- sum(fail, na.rm = TRUE)
  n_ok <- n_tot - n_fail
  n_flag <- sum(flag_vec, na.rm = TRUE)
  n_ret <- n_tot - n_flag
  tp_fail <- sum(flag_vec & fail, na.rm = TRUE)
  fp_flag <- sum(flag_vec & !fail, na.rm = TRUE)
  fn_miss <- sum(!flag_vec & fail, na.rm = TRUE)
  data.frame(
    rule = rule_name, truth_free = truth_free,
    n_total = n_tot, n_fail_lt05 = n_fail,
    n_flagged = n_flag, n_retained = n_ret, coverage = n_ret / n_tot,
    failures_captured = tp_fail, sensitivity_capture_rate = if (n_fail > 0L) tp_fail / n_fail else NA_real_,
    miss_rate_fnr = if (n_fail > 0L) fn_miss / n_fail else NA_real_,
    false_positive_rate = if (n_ok > 0L) fp_flag / n_ok else NA_real_,
    flagged_failure_rate = if (n_flag > 0L) tp_fail / n_flag else NA_real_,
    retained_failure_count = fn_miss,
    retained_failure_rate = if (n_ret > 0L) fn_miss / n_ret else NA_real_,
    flagged_mean_rho = if (n_flag > 0L) mean(sub_df$rho[flag_vec], na.rm = TRUE) else NA_real_,
    retained_mean_rho = if (n_ret > 0L) mean(sub_df$rho[!flag_vec], na.rm = TRUE) else NA_real_,
    stringsAsFactors = FALSE
  )
}

stopifnot(nrow(fg_tca)==35L, !anyDuplicated(fg_tca[c("cohort","compartment")]))
flags <- with(fg_tca,list(nnls_abund_status=="GUARD",wuse_abund_status=="GUARD",
 z_var_ratio_bulk<0.2,nnls_abund_status=="GUARD" | z_var_ratio_bulk<0.2,
 matched_guard,matched_guard | z_var_ratio_bulk<0.2,z_var_ratio_truth_retro<0.25))
stopifnot(all(is.finite(fg_tca$rho)),!anyNA(unlist(flags)))
rules <- c("Abundance_GUARD_Wnnls","Abundance_GUARD_Wuse","Bulk_VarRatio_lt_0.20_CompGuard","Joint_FullAbund_or_BulkVar_lt_0.20","Abundance_GUARD_MatchedSubset_Sensitivity","Joint_MatchedAbund_or_BulkVar_lt_0.20_Sensitivity","Retrospective_Truth_VarRatio_lt_0.25")
conf_df <- do.call(rbind,lapply(seq_along(flags),function(i) eval_rule(fg_tca,flags[[i]],rules[i],i!=7)))
conf_df$sample_scope <- c("full_cohort","full_cohort","matched_subset","full_cohort_abund+matched_bulkvar","matched_subset","matched_subset","matched_subset")
conf_df$diagnostic_stage <- c("pre_analysis","pre_analysis","post_reconstruction","combined","pre_analysis_sensitivity","combined_sensitivity","retrospective_mechanistic")
conf_df <- conf_df[c("rule","sample_scope","diagnostic_stage",setdiff(names(conf_df),c("rule","sample_scope","diagnostic_stage")))]
write.table(conf_df,args[3],sep="\t",row.names=FALSE,quote=FALSE)
