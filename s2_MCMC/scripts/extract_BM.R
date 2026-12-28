library(cmdstanr)
suppressPackageStartupMessages(library(tidyverse))
library(bayesplot)
library(bayestestR)
library(mcmcse)
library(rlist)  #for list.rbind()

setwd("~/Study2/basic_DDM.New")

data_dir =  "basicDDM.setting2"
files = list.dirs(data_dir, full.names=F, recursive=F)

# Preparation of the data
names_params = c("a1", "a2", "v1", "v2", "v3", "t0", "w")
pars_params = list( "v1" = "v1", "v2" = "v2","v3" = "v3","w"="w", "t0"="t0", "a1"="a1", "a2"="a2")
pars_summary  = list("a1"="a[1]", "a2"="a[2]", "w"="w", "v1"="v[1]", "v2"="v[2]","v3"="v[3]", "t0"="t0") 

results = list("a1"=NA, "a2"=NA, "v1"=NA, "v2"=NA,"v3"=NA, "t0"=NA, "w"=NA)

trials = c(100, 200, 500)
length(trials)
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


for (i in 1:length(files)) {
  
  parameter_set = files[i] 
  
  for (NTrials in 1:length(trials)) { 
    base_path = file.path(data_dir, parameter_set, trials[NTrials], "fit_new")
    true_params = readRDS(file.path(data_dir, parameter_set, trials[NTrials], "params.rds"))
    if (!("fit.rds" %in% list.files(base_path))) # directory with completed fit?
      next
    print(paste0("Read parameter_set ", parameter_set, ", trials ", trials[NTrials]))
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
    for (par in names_params) {
      if (pars_summary[[par]] %in% summary$variable) {
        index = length(trials)*(i-1)+(NTrials)
        cat("Calculating HDI for parameter:", par, "in file:","for trial number", NTrials, parameter_set, "\n")
        results[[par]][index,"parameter"] = par
        results[[par]][index,"parameter_set"] = parameter_set
        results[[par]][index,"trial_number"] = trials[NTrials] 
        results[[par]][index,"true"] = true_params[[pars_params[[par]]]]
        results[[par]][index,"50%"] = summary$median[which(summary$variable == pars_summary[[par]])] 
        results[[par]][index,"mean"] = summary$mean[which(summary$variable == pars_summary[[par]])]
        results[[par]][index,"sd"] = summary$sd[which(summary$variable == pars_summary[[par]])]
        results[[par]][index,"bias(mean-true)"] = results[[par]][index,"mean"] - results[[par]][index,"true"]
        results[[par]][index,"95%-HDI_low"] = hdi_95$CI_low[which(hdi_95$Parameter == pars_summary[[par]])] 
        results[[par]][index,"95%-HDI_high"] = hdi_95$CI_high[which(hdi_95$Parameter == pars_summary[[par]])]
        results[[par]][index,"50%-HDI_low"] = hdi_50$CI_low[which(hdi_50$Parameter == pars_summary[[par]])] 
        results[[par]][index,"50%-HDI_high"] = hdi_50$CI_high[which(hdi_50$Parameter == pars_summary[[par]])] 
        results[[par]][index,"NEff_ratio"] = neff_ratio(fit)[which(names(neff_ratio(fit)) == pars_summary[[par]])]
        results[[par]][index,"Rhat"] = round(summary$rhat[which(summary$variable == pars_summary[[par]])], 2)
        results[[par]][index,"timetosample"] = timetosample
        results[[par]][index,"threads_per_chain"] = fit$metadata()$threads_per_chain
        results[[par]][index,"NEff"] = summary$ess_bulk[which(summary$variable == pars_summary[[par]])]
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

results_dir <- "results_BM_s2"
dir.create(results_dir, showWarnings = FALSE)

saveRDS(results, file.path(results_dir, "results.rds"))
saveRDS(small_NEff, file.path(results_dir, "small_NEff.rds"))
saveRDS(small_NEff_ratio, file.path(results_dir, "small_NEff_ratio.rds"))
saveRDS(big_Rhat, file.path(results_dir, "big_Rhat.rds"))
saveRDS(warnings, file.path(results_dir, "warnings.rds"))
saveRDS(failed_chains, file.path(results_dir, "failed_chains.rds"))







