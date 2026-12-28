library(cmdstanr)
library(tidyverse)
setwd("~/Study2/basic_DDM.New")

results_dir   <- file.path("real.data.revision", "results")
subject_range <- c("jf", "kr", "nh")
instructions  <- c("accuracy", "speed")
k             <- 33

# =====================================================================
# Priors: MUST be identical to the priors in PW.stan
#   (dgamma uses shape-RATE, like Stan's gamma(alpha, beta))
# =====================================================================
log_prior <- function(param, theta) {
  if (startsWith(param, "v")) {
    dnorm(theta, mean = 0, sd = 4, log = TRUE)
  } else if (startsWith(param, "a")) {
    dgamma(theta, shape = 2.7, rate = 1/0.8, log = TRUE)
  } else if (param == "z") {
    dbeta(theta, shape1 = 2, shape2 = 2, log = TRUE)
  } else if (param == "t0") {
    dgamma(theta, shape = 3.9, rate = 1/0.15, log = TRUE)
  }
}

# =====================================================================
# Shard table and parameter -> shard mapping
# =====================================================================
make_shards <- function(k) {
  if (k %% 2 == 0) {
    shards <- tibble(cond1 = 1:(k / 2),           part1 = "all",
                     cond2 = k:(k / 2 + 1),       part2 = "all")
  } else {
    m <- (k + 1) / 2
    outer <- tibble(cond1 = seq_len(m - 2),        part1 = "all",
                    cond2 = k + 1 - seq_len(m - 2), part2 = "all")
    inner <- tibble(cond1 = c(m - 1, m),           part1 = c("all", "second"),
                    cond2 = c(m, m + 1),           part2 = c("first", "all"))
    shards <- bind_rows(outer, inner)
  }
  shards %>% mutate(shard = row_number(), .before = 1)
}

shards     <- make_shards(k)
shards_all <- crossing(instr = instructions, shards)   # 34 rows: 17 shards x 2 instructions

param_map <- bind_rows(
  # drift rates: shared across instructions; v[1] = cond1, v[2] = cond2
  shards_all %>% transmute(instr, shard, parameter = paste0("v", cond1), stan_name = "v[1]"),
  shards_all %>% transmute(instr, shard, parameter = paste0("v", cond2), stan_name = "v[2]"),
  # boundary separation: one per instruction
  shards_all %>% transmute(instr, shard, parameter = paste0("a_", instr), stan_name = "a"),
  # bias and non-decision time: shared by all shards
  shards_all %>% transmute(instr, shard, parameter = "z",  stan_name = "w"),
  shards_all %>% transmute(instr, shard, parameter = "t0", stan_name = "t0")
)

param_order <- c(paste0("v", 1:k), "a_accuracy", "a_speed", "z", "t0")
D <- length(param_order)

# Check Q per parameter: v_k = 2, v17 = 4, a_accuracy = a_speed = 17, z = t0 = 34
Q_table <- count(param_map, parameter, name = "Q")   # how many shards per parameter
print(Q_table, n = Inf)                               # show all rows
Qd <- setNames(Q_table$Q, Q_table$parameter)[param_order]

stan_vars <- c("v[1]", "v[2]", "a", "w", "t0")

# =====================================================================
# Consensus (covariance) + calibrated consensus posterior
# =====================================================================
results   <- list()
cons_list <- list()


for (subj in subject_range) {
  
  # ---- Reset for each subject ----
  Lam <- matrix(0, D, D, dimnames = list(param_order, param_order))   # sum of W_q
  b   <- NULL                                                         # sum of W_q theta_ql
  
  for (instr in c("accuracy", "speed")) {
    for (q in 1:17) {
      shard_dir <- file.path(results_dir, subj, instr, paste0("S", q))
      
      if (!file.exists(file.path(shard_dir, "fit.rds")))
        stop("Missing or failed fit: ", shard_dir)
      
      fit_obj <- as_cmdstan_fit(file.path(shard_dir, paste0("fit-", 1:4, ".csv")))
      
      # Stan 参数名 -> 全局参数名（这个 shard 是哪两个条件、哪个 instruction）
      rows <- param_map[param_map$instr == instr & param_map$shard == q, ]
      rename <- setNames(rows$parameter, rows$stan_name)
      
      d <- fit_obj$draws(stan_vars, format = "draws_matrix")
      colnames(d) <- rename[colnames(d)]               # e.g. v1, v33, a_accuracy, z, t0
      stopifnot(!anyNA(colnames(d)), ncol(d) == 5)
      
      if (is.null(b)) b <- matrix(0, nrow(d), D, dimnames = list(NULL, param_order))
      stopifnot(nrow(d) == nrow(b))                    # every shard must have the same number of draws
      
      # Precision matrix of this shard (5 × 5)
      P <- solve(cov(d))
      
      # add to the D × D matrix Lam (0 for absent params)
      idx <- colnames(d)
      Lam[idx, idx] <- Lam[idx, idx] + P
      
      # Add each weighted draw (P %*% theta_l) to the numerator b
      b[, idx] <- b[, idx] + d %*% P
      
      message("Read ", subj, " | ", instr, " | S", q)
      
    }
  }
  
  # ---- consensus draws: theta_l = Lam^{-1} b_l, for all draws at once ----
  theta <- b %*% solve(Lam)
  colnames(theta) <- param_order
  
  # =====================================================
  # importance sampling
  # =====================================================
  # 每个 draw、每个参数的 log prior (4000 x 37)
  log_p <- matrix(NA, nrow(theta), D, dimnames = list(NULL, param_order))
  for (param in param_order) {
    log_p[, param] <- log_prior(param, theta[, param])
  }
  
  # log w = sum_d (1 - Q_d) * log p(theta_d)   —— 每个 draw 一个权重
  log_w <- rep(0, nrow(theta))
  for (param in param_order) {
    log_w <- log_w + (1 - Qd[param]) * log_p[, param]
  }
  
  w_norm <- exp(log_w - max(log_w))
  w_norm <- w_norm / sum(w_norm)
  rel_ess_joint <- 1 / sum(w_norm^2) / length(w_norm)
  
  cons_list[[subj]] <- list()
  
  for (param in param_order) {
    x <- theta[, param]
    
    # calibrated：用联合权重
    calib_mean <- sum(w_norm * x)
    calib_sd   <- sqrt(sum(w_norm * (x - calib_mean)^2))
    
    results[[length(results) + 1]] <- tibble(
      subject       = subj,
      parameter     = param,
      Q             = Qd[[param]],
      cons_mean     = mean(x),
      cons_sd       = sd(x),
      calib_mean    = calib_mean,
      calib_sd      = calib_sd,
      rel_ess_joint = rel_ess_joint
    )
    
    # keep draws + weights for plotting (e.g. Figure 19); the weights are shared by all parameters
    cons_list[[subj]][[param]] <- list(draws = x, w = w_norm)
  }
}
 
results <- bind_rows(results)

# =====================================================================
# Save and report
# =====================================================================
write_csv(results, "~/Study2/real.data/consensus_rr98.csv")

results <- read.csv("~/Study2/real.data/consensus_rr98.csv")
# 
# # Lowest relative ESS (the value reported in the paper)
results %>%
  group_by(subject) %>%
  summarise(min_rel_ess = round(min(rel_ess_joint), 3),
            which_param = parameter[which.min(rel_ess_joint)]) %>%
  print()


#---------
# Plot
#------------

drift_df <- results %>%
  filter(str_detect(parameter, "^v\\d+$")) %>%           # keep v1 ... v33 only
  mutate(cond     = as.numeric(str_remove(parameter, "v")),
         strength = cond - 1,                             # back to 0-32
         lower    = calib_mean - calib_sd,
         upper    = calib_mean + calib_sd)
write.csv(drift_df, "../real.data/drift_df.csv")
# 
p_drift <- ggplot(drift_df, aes(x = strength, y = calib_mean)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.4, colour = "grey50") +
  geom_point(size = 1.0, color="orange") +
  scale_y_continuous(breaks = c(-4, -2, 2, 4)) +   # y 轴只标 -4, -2, 2, 4
  facet_wrap(~ subject, nrow = 1) +
  labs(x = "Brightness level (strength, 0 = darkest, 32 = brightest)",
       y = "Drift rate ") +
  theme_bw()
# 
p_drift

ggsave(file.path(results_dir, "drift_rates_by_participant.png"),
       p_drift, width = 10, height = 3.5, dpi = 300)

other_params <- results %>% 
  filter(!grepl("^v[0-9]+$", parameter)) %>%        # 去掉 v1–v33
  mutate(across(where(is.double), ~ sprintf("%.3f", .x)))   # Q 是整数，不受影响

writeLines(
  knitr::kable(other_params, format = "pipe", align = "llrrrrrr"),
  "../real.data/other_params.md"
)

