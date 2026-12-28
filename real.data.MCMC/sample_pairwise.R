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

# compile the model
file <- file.path(cmdstan_path(),"study2","basicDDM","real.data.example", "PW.stan") 
mc <- cmdstan_model(file)

#=====================================================================
# Outside-in partition of k conditions
#   cond1 is always the lower condition (-> v[1]), cond2 the higher (-> v[2])
#   part = "all", "first" (first half of trials) or "second" (second half)
# =====================================================================

make_shards <- function(k) {
  if (k %% 2 == 0) {
    shards <- tibble(cond1 = 1:(k / 2),           part1 = "all",
                     cond2 = k:(k / 2 + 1),       part2 = "all")
  } else {
    m <- (k + 1) / 2                               # middle condition
    outer <- tibble(cond1 = seq_len(m - 2),        part1 = "all",
                    cond2 = k + 1 - seq_len(m - 2), part2 = "all")
    inner <- tibble(cond1 = c(m - 1, m),           part1 = c("all", "second"),
                    cond2 = c(m, m + 1),           part2 = c("first", "all"))
    shards <- bind_rows(outer, inner)
  }
  shards %>% mutate(shard = row_number(), .before = 1)
}

# check
make_shards(k=33)

results_dir <- file.path("real.data.revision", "results")

for (subj in subject_range) {
  
  # Load and block the raw data for this subject
  raw_data    <- read_csv(file.path(data_dir, subj, "data.csv"))
  
  for (instr in c("accuracy", "speed")) { 
    
    data1<- raw_data %>% filter(instruction == instr) %>% 
      arrange(session, block, trial) %>% 
      mutate(cond_num = strength+1)          # 0-32 -> 1-33)
    
    k <- n_distinct(data1$cond_num)      # 33
    m <- (k + 1) / 2                 # middle condition, 17
    
    data2 <- data1 %>%
      group_by(cond_num) %>%
      mutate(trial_idx = row_number(),          # 在本条件里是第几个 trial（1, 2, 3, ...）
             n_cond    = n()) %>%               # 本条件一共有几个 trial
      ungroup() %>%
      mutate(part = case_when(
        cond_num != m                  ~ "all",     # 其他条件：全部使用
        trial_idx <= floor(n_cond / 2) ~ "first",   # 中间条件的前一半 -> S16
        TRUE                           ~ "second"   # 中间条件的后一半 -> S17
      )) %>%
      select(-trial_idx, -n_cond)
    
    shards <- make_shards(k)
      
      for (q in 1:nrow(shards)) {
        
        sh <- shards[q, ]
        
        if (q <= 15) {
          # ---- shard 1-15：两个条件都用全部 trial ----
          d <- data2 %>%
            filter(cond_num %in% c(sh$cond1, sh$cond2))
          
        } else if (q == 16) {
          # ---- shard 16：条件 16 的全部 + 条件 17 的前一半 ----
          d <- bind_rows(
            data2 %>% filter(cond_num == 16),
            data2 %>% filter(cond_num == 17, part == "first")
          )
          
        } else if (q == 17) {
          # ---- shard 17：条件 17 的后一半 + 条件 18 的全部 ----
          d <- bind_rows(
            data2 %>% filter(cond_num == 17, part == "second"),
            data2 %>% filter(cond_num == 18)
          )
        }
        
        d <- d %>% mutate(cnd = ifelse(cond_num == sh$cond1, 1, 2))   # cond1 -> v[1], cond2 -> v[2]
        
      output_dir <- file.path(results_dir, subj, instr, paste0("S", q))
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      if ("fit.rds" %in% list.files(output_dir))  # check if fit was already done
        next
      print(paste0("Subject ", subj, " Instruction ", instr, " Shards ", q))
      
      stan.data = list(
        N = nrow(d),     # Number of Trials
        cnd_v = d$cnd,     # stimulus type (1,2)
        Ncnds_v = length(unique(d$cnd)),
        rt = d$rt,       # Rt in seconds!
        resp = d$response_num    # response (0=lower threshold, 1=upper threshold)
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
      
      fit <- try({setTimeLimit(elapsed = time_limit); 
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
      
      if (is(fit, "try-error")) {
        write(paste0("Analysis interrupted since time elapsed (in minutes): ", round(time_limit/60, 2)), file = file.path(output_dir, "stop_report_time.txt"), append=TRUE)
        write(paste0(" || Timeout, Subj", round(time_limit/60, 2), ", ", subj, ", ", NTrials), file = file.path(data_dir, "stop_reports_time.txt"), append=TRUE)
      } else {
        saveRDS(m, file.path(output_dir, "fit.rds"))
        sink(file.path(output_dir, "inference.txt"))
        print(fit$cmdstan_summary())
        sink()
      }
    } #end shard 
  } #end instruction
}#end subject
