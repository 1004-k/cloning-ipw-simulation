# ============================================================
# 07_export_tables.R
# Export clean CSV tables.
# ============================================================

export_manuscript_tables <- function(perf_path = "output_pilot/perf_smmr.csv",
                                     equivalence_path = "output_pilot/equivalence_check_baseline.csv",
                                     table_dir = "tables") {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table first.")
  dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
  perf <- data.table::fread(perf_path)
  tab_primary <- make_manuscript_table_primary(perf)
  data.table::fwrite(tab_primary, file.path(table_dir, "table_primary_operating_characteristics.csv"))

  tab_stress <- make_manuscript_table_stress(perf)
  data.table::fwrite(tab_stress, file.path(table_dir, "table_secondary_positivity_stress.csv"))

  tab_specs <- make_model_specification_table()
  data.table::fwrite(tab_specs, file.path(table_dir, "table_model_specifications.csv"))

  tab_weights <- perf[, .(
    family, grace_regime, implementation, role, result_role, gamma_switch, model_spec,
    median_ess = round(median_ess, 0),
    median_p99_weight = round(median_p99_weight, 2),
    median_max_weight = round(median_max_weight, 2),
    n_success
  )]
  data.table::fwrite(tab_weights, file.path(table_dir, "table_weight_diagnostics.csv"))

  taxonomy <- make_decision_taxonomy_table()
  data.table::fwrite(taxonomy, file.path(table_dir, "table_decision_taxonomy.csv"))

  if (file.exists(equivalence_path)) {
    eq <- data.table::fread(equivalence_path)
  } else {
    eq <- make_equivalence_table(perf)
  }
  data.table::fwrite(eq, file.path(table_dir, "table_baseline_equivalence_check.csv"))

  invisible(list(primary = tab_primary, stress = tab_stress, specs = tab_specs, weights = tab_weights, taxonomy = taxonomy, equivalence = eq))
}
