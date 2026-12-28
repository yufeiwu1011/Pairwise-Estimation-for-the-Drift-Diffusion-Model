rm(list = ls())
library(rtdists)
library(tidyverse)
library(cmdstanr)
library(readr)

setwd("~/Study2/basic_DDM.New")
set_cmdstan_path("~/.cmdstan/cmdstan-2.35.0")

data_dir      <- "real.data.revision"
time_limit    <- 60 * 60 * 2
subject_range <- c("jf", "kr", "nh")


#Compile
stan_file <- file.path(cmdstan_path(), "study2", "basicDDM",
                       "real.data.example", "BM.stan")
mc <- cmdstan_model(stan_file)

print(paste("Fitting subjects:", str(subject_range))) 
for (subj in subject_range) {
  subj_dir = file.path(data_dir, subj)
  output_dir = file.path(subj_dir, 'full_fit')
  if ("fit.rds" %in% list.files(output_dir))  # check if fit was already done
    next
  print(paste0("Subject ", subj))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  data = read.csv(file.path(subj_dir, "data.csv")) %>% 
    mutate(
      strength    = as.integer(factor(strength,     levels = 0:32)),
      instruction = as.integer(factor(instruction,  levels = c("speed", "accuracy"))))
  
  
  stan.data = list(
    N = nrow(data),     # Number of Trials
    Ncnds_v = length(unique(data$strength)),
    Ncnds_a = length(unique(data$instruction)),
    rt = data$rt,       # Rt in seconds!
    cnd_v = as.integer(data$strength),
    cnd_a = as.integer(data$instruction),
    resp = data$response_num  
    
  )
  
  # configure init values and fixed values for different models
  init.stan = function(){
    L = list()
    for (i in 1:4) {
      L[[i]] = list(
        # set initial values to plausible values
        a = c(0.85, 2.0) + runif(2, -0.1, 0.1),
        v = seq(-3, 3, length.out = 33) + runif(33, -0.2, 0.2),
        w = 0.5 + runif(1, -0.05, 0.05),
        t0 = 0.1 + runif(1, 0.02, 0.02)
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
  } else {
    saveRDS(m, file.path(output_dir, "fit.rds"))
    sink(file.path(output_dir, "inference.txt"))
    print(m$cmdstan_summary())
    sink()
  } #end else try
} #end for each subj
