library(cmdstanr)
library(tidyverse)
setwd("~/Study2/basic_DDM.New")

param_mapping <- list(
  v1 = list(fit_M1 = "v[1]", fit_M2 = "v[1]", fit_M4 = "v[1]", fit_M5 = "v[1]"),
  v2 = list(fit_M1 = "v[2]", fit_M3 = "v[1]", fit_M4 = "v[2]", fit_M6 = "v[1]"),
  v3 = list(fit_M2 = "v[2]", fit_M3 = "v[2]", fit_M5 = "v[2]", fit_M6 = "v[2]"),
  a1 = list(fit_M1 = "a", fit_M2 = "a", fit_M3 = "a"),
  a2 = list(fit_M4 = "a", fit_M5 = "a", fit_M6 = "a"),
  z  = list(fit_M1 = "w",  fit_M2 = "w",  fit_M3 = "w",  fit_M4 = "w",  fit_M5 = "w",  fit_M6 = "w"),
  t0 = list(fit_M1 = "t0", fit_M2 = "t0", fit_M3 = "t0", fit_M4 = "t0", fit_M5 = "t0", fit_M6 = "t0")
)

data_dir <- "basicDDM.setting2"
files    <- list.dirs(data_dir, full.names = FALSE, recursive = FALSE)
trials   <- c(100, 200, 500)

log_prior <- function(param, theta) {
  if (param %in% c("v1", "v2", "v3")) {
    # normal(0, 4)
    return(dnorm(theta, mean = 0, sd = 4, log = TRUE))
  } else if (param %in% c("a1", "a2")) {
    # gamma(2.7, 0.8)
    return(dgamma(theta, shape = 2.7, rate = 1/0.8, log = TRUE))
  } else if (param == "z") {
    # w ~ beta(2,2)
    return(dbeta(theta, shape1 = 2, shape2 = 2, log = TRUE))
  } else if (param == "t0") {
    # gamma(3.9, 0.15)
    return(dgamma(theta, shape = 3.9, rate = 1/0.15, log = TRUE))
  }
}

parameters <- c("v1", "v2", "v3", "a1", "a2", "z", "t0")
models     <- paste0("fit_M", 1:6)

# 每个参数出现在几个 shard：v1/v2/v3 = 4, a1/a2 = 3, z/t0 = 6
Qd <- sapply(parameters, function(p) length(param_mapping[[p]]))

# ---- 每个 model 的 Stan 参数名 -> 全局参数名（Table 2 右表）----
rename <- list(
  fit_M1 = c("v[1]" = "v1", "v[2]" = "v2", a = "a1", w = "z", t0 = "t0"),  # 条件 (1,2)，speed
  fit_M2 = c("v[1]" = "v1", "v[2]" = "v3", a = "a1", w = "z", t0 = "t0"),  # (1,3)
  fit_M3 = c("v[1]" = "v2", "v[2]" = "v3", a = "a1", w = "z", t0 = "t0"),  # (2,3)
  fit_M4 = c("v[1]" = "v1", "v[2]" = "v2", a = "a2", w = "z", t0 = "t0"),  # 条件 (4,5)，accuracy
  fit_M5 = c("v[1]" = "v1", "v[2]" = "v3", a = "a2", w = "z", t0 = "t0"),  # (4,6)
  fit_M6 = c("v[1]" = "v2", "v[2]" = "v3", a = "a2", w = "z", t0 = "t0")   # (5,6)
)

names_df <- c("parameter_set", "Trials", "parameter", "cons_mean", "cons_sd",
              "calib_mean", "calib_sd", "rel_ess_joint","ess")
df_results <- as.data.frame(matrix(nrow = length(files) * length(trials) * length(parameters),
                                   ncol = length(names_df)))
names(df_results) <- names_df

row_index <- 1
# ---- Create progress bar（每个数据集一步）----
total_steps <- length(files) * length(trials)
pb   <- txtProgressBar(min = 0, max = total_steps, style = 3)
step <- 0

for (i in seq_along(files)) {
  parameter_set <- files[i]
  
  for (NTrials in seq_along(trials)) {
    
    # =====================================================
    # 1. consensus posterior
    # =====================================================
    # Reset before each dataset
    Lam <- matrix(0, 7, 7, dimnames = list(parameters, parameters))   # sum of W_q
    b   <- matrix(0, 4000, 7, dimnames = list(NULL, parameters))  # sum of W_q theta_ql
  
    
    for (m in models) {
      base_path <- file.path(data_dir, parameter_set, trials[NTrials], paste0(m, "_con"))
      
      # read 4 CSV files
      fit_obj <- as_cmdstan_fit(paste0(base_path, "/fit-", 1:4, ".csv"))
      
      d <- fit_obj$draws(c("v[1]", "v[2]", "a", "w", "t0"), format = "draws_matrix")
      colnames(d) <- rename[[m]][colnames(d)]   # 按名字改，4000 × 5
    
      # Precision matrix of this shard (5 × 5)
      P <- solve(cov(d))
      
      # add to the 7 × 7 matrix Lam (0 for absent params)
      idx <- colnames(d)
      Lam[idx, idx] <- Lam[idx, idx] + P
      
      # Add each weighted draw (P %*% theta_l) to the numerator b
      b[, idx] <- b[, idx] + d %*% P
    }
    
    # Consensus draws: theta_l = Lam^{-1} b_l, for all draws at once
    theta <- b %*% solve(Lam)
    colnames(theta) <- parameters
    
    # =====================================================
    # 2. importance sampling（联合权重）
    # =====================================================
    log_p <- matrix(NA, nrow(theta), 7, dimnames = list(NULL, parameters))
    for (param in parameters) {
      log_p[, param] <- log_prior(param, theta[, param])
    }
    
    # log w = sum_d (1 - Q_d) * log p(theta_d)   —— 每个 draw 一个权重
    log_w <- rep(0, nrow(theta))
    for (param in parameters) {
      log_w <- log_w + (1 - Qd[param]) * log_p[, param]
    }
   
    w_norm <- exp(log_w - max(log_w))
    w_norm <- w_norm / sum(w_norm)
    ess <- 1/sum(w_norm^2)
    rel_ess_joint <- 1 / sum(w_norm^2) / length(w_norm)
    
    # =====================================================
    # 3. 每个参数存一行
    # =====================================================
    for (param in parameters) {
      x <- theta[, param]
      
      # calibrated：用联合权重
      calib_mean <- sum(w_norm * x)
      calib_sd   <- sqrt(sum(w_norm * (x - calib_mean)^2))
      
      df_results[row_index, ] <- list(
        parameter_set = parameter_set,
        Trials        = trials[NTrials],
        parameter     = param,
        cons_mean     = mean(x),
        cons_sd       = sd(x),
        calib_mean    = calib_mean,
        calib_sd      = calib_sd,
        rel_ess_joint = rel_ess_joint,
        ess           = ess
      )
      row_index <- row_index + 1
    }
    
    step <- step + 1
    setTxtProgressBar(pb, step)
  }
}
close(pb)

write.csv(df_results, "../s2.script/consensus_posterior_cov1.csv")

# 每个 dataset 有 7 行，ess 相同，只留一行
ess_tab <- unique(df_results[, c("parameter_set", "Trials", "ess")])

nrow(ess_tab)                     # 应为 300
sum(is.na(ess_tab$ess))           # 应为 0

# 需要排除的
subset(ess_tab, ess < 50)

# 每个 n 的概况
aggregate(ess ~ Trials, ess_tab,
          function(x) c(min = min(x), median = median(x), excluded = sum(x < 50)))

# ESS 最低的 10 个
head(ess_tab[order(ess_tab$ess), ], 10)

