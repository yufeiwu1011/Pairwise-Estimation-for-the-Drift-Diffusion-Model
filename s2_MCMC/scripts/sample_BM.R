rm(list=ls())
library(tidyverse) 
library(cmdstanr)
library(readr)

#set cmdstan to ddm-7pm
set_cmdstan_path("~/.cmdstan/cmdstan-2.35.0") 

setwd("~/Study2/basic_DDM.New")

time_limit = 60*60*2 
subject_range = 1:100
NumberTrials = c(100,200, 500)
data_dir = "basicDDM.setting2"

# compile the model
file <- file.path(cmdstan_path(),"study2", "basicDDM","setting2_new","BM_s2.stan") 
mc <- cmdstan_model(file)


print(paste("Fitting subjects:", str(subject_range))) 
for (subj in subject_range) {
  for(NTrials in NumberTrials){
    subj_dir = file.path(data_dir, formatC(subj, width = 4, flag = "0"), NTrials)
    output_dir = file.path(subj_dir, 'fit_new')
    if ("fit.rds" %in% list.files(output_dir))  # check if fit was already done
      next
    print(paste0("Subject ", subj, ", trials: ", NTrials))
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    sim.data = read.table(file.path(subj_dir, "data.dat"))
    colnames(sim.data) <- c( "rt","cnd_a", "cnd_v","resp")
    
    stan.data = list(
      N = nrow(sim.data),     # Number of Trials
      Ncnds_a= length(unique(sim.data$cnd_a)), #2
      Ncnds_v= length(unique(sim.data$cnd_v)), #2
      cnd_a = sim.data$cnd_a,     # 
      cnd_v = sim.data$cnd_v,
      rt = exp(sim.data$rt),       # Rt in seconds!
      resp = sim.data$resp,    # response (0=lower threshold, 1=upper threshold)
      min_rt = min(exp(sim.data$rt))
    )
    
    # configure init values and fixed values for different models
    init.stan = function(){
      L = list()
      for (i in 1:4) {
        L[[i]] = list(
          # set initial values to plausible values
          a = 1.71 + runif(2, -0.2, 0.2),
          v = 0 + runif(3, -0.2, 0.2),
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
  }
} #end foreach subj


