rm(list=ls())
library(tidyverse) 
library(cmdstanr)
library(readr)
setwd("~/Study2/basic_DDM.New")


#set cmdstan to ddm-7pm
set_cmdstan_path("~/.cmdstan/cmdstan-2.35.0") 

time_limit = 60*60*2 
subject_range = 1:100
NumberTrials = c(100,200, 500)
data_dir = "basicDDM.setting2"

# Define model-specific conditions
models <- list(
  fit_M1 = list(filter = list(cnd_a = 1L, cnd_v = c(1, 2), grp = c(1,1))),
  fit_M2 = list(filter = list(cnd_a = 1L, cnd_v = c(1, 3), grp = c(2,1))),
  fit_M3 = list(filter = list(cnd_a = 1L, cnd_v = c(2, 3), grp = c(2,2))),
  fit_M4 = list(filter = list(cnd_a = 2L, cnd_v = c(1, 2), grp = c(1,1))),
  fit_M5 = list(filter = list(cnd_a = 2L, cnd_v = c(1, 3), grp = c(2,1))),
  fit_M6 = list(filter = list(cnd_a = 2L, cnd_v = c(2, 3), grp = c(2,2)))
)

# compile the model
file <- file.path(cmdstan_path(),"study2","basicDDM","setting2_new","PW_s2.stan") 
mc <- cmdstan_model(file)

print(paste("Fitting subjects:", str(subject_range))) 
for (subj in subject_range) {
  for(NTrials in NumberTrials){
    subj_dir = file.path(data_dir, formatC(subj, width = 4, flag = "0"), NTrials)
    
    # ---- read data and assign groups ONCE per subject x NTrials ----
    sim.data = read.table(file.path(subj_dir, "data.dat"))
    colnames(sim.data) <- c("rt", "cnd_a", "cnd_v", "resp")
    
    sim.data_partition <- sim.data %>%
      group_by(cnd_v, cnd_a) %>%
      mutate(
        row_id = row_number(),
        group_id = rep(1:2, length.out = n())   # 1, 2, 1, 2, ... (no sample())
      ) %>%
      ungroup()
    
    # Loop through each model
    for (model_name in names(models)) {
      pair_info<- models[[model_name]]
      subset_cnd_v <- pair_info$filter$cnd_v
      subset_cnd_a <- pair_info$filter$cnd_a
      subset_grp <- pair_info$filter$grp
      
      output_dir = file.path(subj_dir,paste0(model_name, "_con"))
      if ("fit.rds" %in% list.files(output_dir))  # check if fit was already done
        next
      print(paste0("Subject ", subj, ", trials: ", NTrials, ", Model", paste0(model_name, "_con")))
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      
      sim.data1 <- sim.data_partition %>%
        filter(cnd_a == subset_cnd_a) %>%
        filter(
          (cnd_v == subset_cnd_v[1] & group_id == subset_grp[1]) |
            (cnd_v == subset_cnd_v[2] & group_id == subset_grp[2])
        ) %>%
        mutate(cnd_v1 = ifelse(cnd_v == subset_cnd_v[1], 1, 2))
     
      stan.data = list(
        N = nrow(sim.data1),     # Number of Trials
        Ncnds_v= length(unique(sim.data1$cnd_v1)), #2
        cnd_v = sim.data1$cnd_v1,     # speed condition = 1, neutral condition =2
        rt = exp(sim.data1$rt),       # Rt in seconds!
        resp = sim.data1$resp,    # response (0=lower threshold, 1=upper threshold)
        min_rt = min(exp(sim.data1$rt))
      )
      
      
      # configure init values and fixed values for different models
      init.stan = function(){
        L = list()
        for (i in 1:4) {
          L[[i]] = list(
            # set initial values to plausible values
            a = 1.71 + runif(1, -0.2, 0.2),
            v = 0 + runif(2, -0.2, 0.2),
            w = 0.5 + runif(1, -0.1, 0.1),
            t0 = runif(1, 0.1, 0.2)
            
          )
        }
        return (L)
      }
      
      m <- try({setTimeLimit(elapsed = time_limit); 
        mc$sample(data=stan.data,
                  init = init.stan(),
                  max_treedepth = 10,  # reduces number of function calls/iteration
                  adapt_delta = 0.8,
                  refresh = 500,
                  iter_sampling = 1000,
                  iter_warmup = 1000,
                  chains = 4,
                  parallel_chains = 4,
                  output_dir = output_dir,
                  output_basename = "fit",
                  save_warmup = TRUE
        )})   
      if (is(m, "try-error")) {
        write(paste0("Analysis interrupted since time elapsed (in minutes): ", round(time_limit/60, 2)), file = file.path(output_dir, "stop_report_time.txt"), append=TRUE)
        write(paste0(" || Timeout, Subj, Trials: ", round(time_limit/60, 2), ", ", subj, ", ", NTrials), file = file.path(data_dir, "stop_reports_time.txt"), append=TRUE)
      } else {
        saveRDS(m, file.path(output_dir, "fit.rds"))
        sink(file.path(output_dir, "inference.txt"))
        print(m$cmdstan_summary())
        sink()
      } #end else try
    }#end for model_name
  } #end for NTrials
} #end for each subj



