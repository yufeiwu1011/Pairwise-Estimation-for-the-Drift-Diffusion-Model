rm(list=ls())
library(tidyverse) 
library(cmdstanr)
library(readr)


#set cmdstan to ddm-7pm
set_cmdstan_path("~/.cmdstan/cmdstan-2.35.0")  # set correspondingly
setwd("~/Study2/basic_DDM.New")

time_limit = 60*60*2 
subject_range = 1:100
NumberTrials = c(100, 200, 500)
data_dir = "basicDDM.setting1"  


print(paste("Fitting subjects:", str(subject_range))) 

pair_group_map <- list(
  fit_M1_con = list(cnd = c(1,2), grp = c(1,1)),
  fit_M2_con = list(cnd = c(1,3), grp = c(2,1)),
  fit_M3_con = list(cnd = c(1,4), grp = c(3,1)),
  fit_M4_con = list(cnd = c(2,3), grp = c(2,2)),
  fit_M5_con = list(cnd = c(2,4), grp = c(3,2)),
  fit_M6_con = list(cnd = c(3,4), grp = c(3,3))
)

# compile the model
file <- file.path(cmdstan_path(),"study2","basicDDM","setting1_new", "unit_s1.stan") 
mc <- cmdstan_model(file)

for (subj in subject_range) {
  for(NTrials in NumberTrials){

      subj_dir = file.path(data_dir, formatC(subj, width = 4, flag = "0"), NTrials)
      
      sim.data = read.table(file.path(subj_dir, "data.dat"))
      colnames(sim.data) <- c("rt", "cnd", "resp")
      
      sim.data <- sim.data %>%
        group_by(cnd) %>%
        mutate(
          row_id = row_number(),
          group_id = rep(1:3, length.out = n())  # assign 1,2,3 cyclically
        ) %>%
        ungroup()
      
     for (model_name in names(pair_group_map)) {
        pair_info<- pair_group_map[[model_name]]
        subset_cnd <- pair_info$cnd
        subset_grp <- pair_info$grp
      
        output_dir = file.path(subj_dir,model_name)
        if ("fit.rds" %in% list.files(output_dir))  # check if fit was already done
         next
        print(paste0("Subject ", subj, "Trial Number", NTrials, " Model ", model_name))
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
     
      sim.data1<- sim.data %>% 
        filter(
          (cnd == subset_cnd[1] & group_id == subset_grp[1]) | 
            (cnd == subset_cnd[2] & group_id == subset_grp[2])
        ) %>% 
        mutate(cnd1 = ifelse(cnd == subset_cnd[1], 1, 2))
      
      stan.data = list(
        N = nrow(sim.data1),     # Number of Trials
        cnd = sim.data1$cnd1,     # stimulus type (1,2)
        Ncnds = length(unique(sim.data1$cnd1)),
        rt = exp(sim.data1$rt),       # Rt in seconds!
        resp = sim.data1$resp    # response (0=lower threshold, 1=upper threshold)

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
    }#end model condition
  }#end for each Trial number
} #end for each subj

