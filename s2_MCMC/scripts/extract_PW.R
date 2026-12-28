library(cmdstanr)
suppressPackageStartupMessages(library(tidyverse))
library(bayesplot)
library(bayestestR)
library(mcmcse)
library(rlist)  #for list.rbind()

setwd("~/Study2")

data_dir =  "basic_DDM.New/basicDDM.setting2"
files = list.dirs(data_dir, full.names=F, recursive=F)
trials = c(100, 200, 500)

model_conditions <- list(
  fit_M1 = list(filter = list(cnd_a = 1L, cnd_v = c(1, 2))),
  fit_M2 = list(filter = list(cnd_a = 1L, cnd_v = c(1, 3))),
  fit_M3 = list(filter = list(cnd_a = 1L, cnd_v = c(2, 3))),
  fit_M4 = list(filter = list(cnd_a = 2L, cnd_v = c(1, 2))),
  fit_M5 = list(filter = list(cnd_a = 2L, cnd_v = c(1, 3))),
  fit_M6 = list(filter = list(cnd_a = 2L, cnd_v = c(2, 3)))
) 

# Initialize empty list to store all submodel configurations
submodels <- list() 

# Loop over model names
for (model_name in names(model_conditions)) {
  
  subset_pair <- model_conditions[[model_name]]$filter
  a_names <- paste0("a", subset_pair$cnd_a)
  v_names <- paste0("v", subset_pair$cnd_v)
  
  # Build the submodel configuration
  submodels[[model_name]] <- list(
    names_params = c(a_names, v_names, "t0", "w"),
    pars_summary = c(
      setNames(as.list(c("v[1]", "v[2]")), v_names),
      setNames(as.list(rep("a", length(a_names))), a_names),
      list(w = "w", t0 = "t0")
    )
  )
}



for (model_name in names(submodels)) {
  
  cat("\n=======================================\n")
  cat("   PROCESSING:", model_name, "\n")
  cat("=======================================\n")
  
  # Directory where results should be saved  
  results_dir <- paste0("s2.script/setting2.results.", paste0("consensus_",model_name))
  
  # If results exist, skip this model completely
  if (file.exists(file.path(results_dir, "results.rds"))) {
    cat("Skipping", model_name, "- results already exist.\n")
    next
  }
  
  # Create directory if it does not exist
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Extract model configuration
  names_params <- submodels[[model_name]]$names_params
  pars_summary <- submodels[[model_name]]$pars_summary
  
  
  results = list()
  names_df = c("parameter", "parameter_set", "true", "50%", "mean", "sd", "bias(mean-true)", "95%-HDI_low", "95%-HDI_high", "NEff", "NEff_ratio", "Rhat","timetosample", "threads_per_chain")
  df = as.data.frame(matrix(nrow=length(files)*length(trials), ncol=length(names_df)))
  names(df) = names_df
  
  for (par in names_params) {
    results[[par]] = df
  }
  
  small_NEff = list()
  small_NEff_ratio = list()
  big_Rhat = list()
  warnings = list()
  failed_chains = list()
  
  # Loop over parameter sets
  for (i in 1:length(files)) {
    parameter_set = files[i] 
    # Loop over number of trials
    for (NTrials in 1:length(trials)) { 
      true_params = readRDS(file.path(data_dir, parameter_set,trials[NTrials], "params.rds"))
      base_path = file.path(data_dir, parameter_set, trials[NTrials], paste0(model_name,"_con") )
      if (!("fit.rds" %in% list.files(base_path))) next
      cat("Reading:", model_name, " | ",
          "parameter_set:", parameter_set,
          "trials:", trials[NTrials], "\n")
      fit = as_cmdstan_fit(paste0(base_path,  "/fit-", 1:4, ".csv"))
      diag_summary <- fit$diagnostic_summary()
      if (any(is.na(diag_summary$ebfmi))) {
        failed_chains = rbind(failed_chains, c("parameter_set" = parameter_set, "trial_number" = trials[NTrials]))
        next
      }
      timetosample <- mean(fit$time()$chains[,4])
      if (sum(diag_summary$num_divergent, na.rm = TRUE) > 0)
        warnings = rbind(warnings, c("parameter_set" = parameter_set, "trial_number" = trials[NTrials], "divergent transitions" = sum(diag_summary$num_divergent, na.rm = TRUE)))
      summary = fit$summary()
      hdi_95 = bayestestR::hdi(fit$draws(), ci=.95)
      hdi_50 = bayestestR::hdi(fit$draws(), ci=.50)
      # Extract the results for each parameter
      for (par in names_params) {
        if (pars_summary[[par]] %in% summary$variable) {
          index = length(trials)*(i-1)+(NTrials)
          
          results[[par]][index,"parameter"] = par
          results[[par]][index,"parameter_set"] = parameter_set
          results[[par]][index,"trial_number"] = trials[NTrials] 
          if (startsWith(par, "v")) {
            
            # extract number from "v1", "v2", ...
            v_index <- as.numeric(substring(par, 2))
            results[[par]][index, "true"] <- true_params[[paste0("v", v_index)]]
            
          } else if (startsWith(par, "a")) {
            
            # extract number from "a1", "a2", ...
            a_index <- as.numeric(substring(par, 2))
            results[[par]][index, "true"] <- true_params[[paste0("a", a_index)]]
            
          } else {
            
            # for w, t0, etc.
            results[[par]][index, "true"] <- true_params[[par]]
          }
          
          
          idx <- which(summary$variable == pars_summary[[par]])
          
          results[[par]][index, "50%"]  <- summary$median[idx]
          results[[par]][index, "mean"] <- summary$mean[idx]
          results[[par]][index, "sd"]   <- summary$sd[idx]
          results[[par]][index, "bias(mean-true)"] <- summary$mean[idx] - results[[par]][index,"true"]
          # 
          # # HDIs
          results[[par]][index,"95%-HDI_low"]  <- hdi_95$CI_low[hdi_95$Parameter == pars_summary[[par]]]
          results[[par]][index,"95%-HDI_high"] <- hdi_95$CI_high[hdi_95$Parameter == pars_summary[[par]]]
          results[[par]][index,"50%-HDI_low"]  <- hdi_50$CI_low[hdi_50$Parameter == pars_summary[[par]]]
          results[[par]][index,"50%-HDI_high"] <- hdi_50$CI_high[hdi_50$Parameter == pars_summary[[par]]]
          # 
          results[[par]][index,"NEff_ratio"] <- neff_ratio(fit)[pars_summary[[par]]]
          results[[par]][index,"Rhat"] <- summary$rhat[idx]
          results[[par]][index,"timetosample"] <- timetosample
          results[[par]][index,"threads_per_chain"] <- fit$metadata()$threads_per_chain
          results[[par]][index,"NEff"] <- summary$ess_bulk[idx]
          
          if (results[[par]][index,"NEff"] < 400) small_NEff = rbind(small_NEff, results[[par]][index,])
          if (results[[par]][index,"NEff_ratio"] < 0.1) small_NEff_ratio = rbind(small_NEff_ratio, results[[par]][index,])
          if (results[[par]][index,"Rhat"] > 1.01) big_Rhat  = rbind(big_Rhat, results[[par]][index,])
        }
      }
    }
  }
  
  small_NEff[c("parameter", "parameter_set", "trial_number","true", "50%", "NEff", "Rhat")] 
  small_NEff_ratio[c("parameter", "parameter_set", "trial_number", "true", "50%", "NEff", "Rhat")] 
  big_Rhat[c("parameter", "parameter_set", "trial_number","true", "50%", "NEff", "Rhat")]
  warnings 
  
  
  saveRDS(results, file.path(results_dir, "results.rds"))
  saveRDS(small_NEff, file.path(results_dir, "small_NEff.rds"))
  saveRDS(small_NEff_ratio, file.path(results_dir, "small_NEff_ratio.rds"))
  saveRDS(big_Rhat, file.path(results_dir, "big_Rhat.rds"))
  saveRDS(warnings, file.path(results_dir, "warnings.rds"))
  saveRDS(failed_chains, file.path(results_dir, "failed_chains.rds"))
  
  cat("Finished:", model_name, "\n")
}





