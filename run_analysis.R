# P-FOWL | Five-view manuscript reproduction
# Run from the repository root in a fresh R session: source("run_analysis.R")
# Or from a terminal: Rscript run_analysis.R
options(warn=1)
repo_root <- normalizePath(getwd(),winslash="/",mustWork=TRUE)
modules <- c("00_setup.R","01_input_data.R","02_mofa_training.R","03_factor_stability.R",
  "04_statistical_associations.R","05_mofa_weights.R","06_figure1_model_diagnostics.R",
  "06b_figure1_complete.R","07_figure2_factor_associations.R","07b_quality_control.R",
  "08_figure3_strain_signatures.R","09_figure4_developmental_signatures.R",
  "10_figure5_phenotype_correlations.R","11_figure6_adjusted_phenotypes.R",
  "12_figure7_cross_omics_networks.R","13_supplementary_analyses.R",
  "14_export_manuscript_tables.R","15_reproduction_checks.R")
stopifnot(all(file.exists(file.path(repo_root,"scripts",modules))))
analysis_env <- new.env(parent=globalenv())
analysis_env$repo_root <- repo_root
for(script in modules) {
  message("\n=== ",script," ===")
  tryCatch(source(file.path(repo_root,"scripts",script),local=analysis_env,encoding="UTF-8",chdir=FALSE),
    error=function(e) {
      if(exists("main_dir",envir=analysis_env,inherits=FALSE) && dir.exists(analysis_env$main_dir)) {
        # Do not overwrite an existing prior run's status on setup failure.
        if(script!="00_setup.R") writeLines(c(paste("STOPPED in",script),conditionMessage(e),"Partial outputs are retained; do not submit until reviewed."),file.path(analysis_env$main_dir,"REPRODUCTION_STATUS.txt"))
      }
      stop(conditionMessage(e),call.=FALSE)
    })
}
message("\nOutput: ",analysis_env$main_dir)
