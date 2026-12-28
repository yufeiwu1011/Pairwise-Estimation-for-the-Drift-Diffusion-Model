setwd("~/Study2")
library(tidyverse)
library(ggplot2)
library(grid)

results_dir = "s2.script/results_BM_s2"
results <- readRDS(file.path(results_dir, "results.rds"))
trials <- c(100, 200, 500)

select_cols <- c("parameter","parameter_set", "mean","trial_number", "true")

BW_df<- rbind(results[["v1"]][, select_cols],
              results[["v2"]][, select_cols],
              results[["v3"]][, select_cols],
              results[["a1"]][, select_cols],
              results[["a2"]][, select_cols],
              results[["w"]][, select_cols],
              results[["t0"]][, select_cols])


PW_df<- read.csv("s2.script/consensus_posterior_cov.csv", row.names = 1) %>% 
  select(-cons_mean, -cons_sd)

str(BW_df)
str(PW_df)

BW_df$Trials <- BW_df$trial_number
BW_df$parameter_set <- as.integer(BW_df$parameter_set)
BW_df$parameter[BW_df$parameter == "w"] <- "z"


merged_df <- inner_join(
  PW_df,
  BW_df,
  by = c("parameter_set", "Trials", "parameter")
)

Figure10 <- merged_df %>% 
  select(-calib_sd, -trial_number)

write.csv(merged_df, "s2.script/Figure10_cov.csv")

#-----------------------------------------------
# MAE for Full model and pairwise models:Table 6
#------------------------------------------------

mae<- merged_df %>%
  mutate(abs_err_full = abs(true-mean),
         abs_err_pair = abs(true-calib_mean)) %>%  
  group_by(parameter, trial_number) %>%
  summarise(
    MAE_full = mean(abs_err_full),
    MAE_pair = mean(abs_err_pair),
    .groups = "drop" ) %>% 
  mutate(MAE_full_print = round(MAE_full,3),
         MAE_pair_print = round(MAE_pair,3))

sink("s2.script/MAE_s2_table_cov.md")
print(knitr::kable(mae, format = "markdown"))
sink()

#---------
# Figure 10
#------------
library(ggplot2)

ggplot(Figure10 %>% filter(Trials== "100"), aes(x = mean, y = calib_mean)) +
  # geom_errorbar(aes(ymin = min, ymax = max),
  #               width = 0.1, color = "gray60", alpha = 0.7) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color="red") +
  facet_wrap(~ parameter,nrow=1,scales="free") +
  labs(
    x = "Full model estimation",
    y = "Pairwise estimation"
  ) +
  theme_minimal(base_size = 14)

ggplot(Figure10 %>% filter(Trials== "200"), aes(x = mean, y = calib_mean)) +
  # geom_errorbar(aes(ymin = min, ymax = max),
  #               width = 0.1, color = "gray60", alpha = 0.7) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color="red") +
  facet_wrap(~ parameter,nrow=1,scales="free") +
  labs(
    x = "Full model estimation",
    y = "Pairwise estimation"
  ) +
  theme_minimal(base_size = 14)

ggplot(Figure10 %>% filter(Trials== "500"), aes(x = mean, y = calib_mean)) +
  # geom_errorbar(aes(ymin = min, ymax = max),
  #               width = 0.1, color = "gray60", alpha = 0.7) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color="red") +
  facet_wrap(~ parameter,nrow=1,scales="free") +
  labs(
    x = "Full model estimation",
    y = "Pairwise estimation"
  ) +
  theme_minimal(base_size = 14)

#----------------------------
# Calculate RMSE and plot 
#--------------------------

# Calculate correlation grouped by trial_number

rmse_summary1 <-merged_df %>%
  mutate(sq_err_full = (true-mean)^2,
         sq_err_pair = (true-calib_mean)^2) %>% 
  group_by(trial_number,parameter) %>%
  summarise(
    rmse_BM = sqrt(mean(sq_err_full)),  # RMSE for `average`
    rmse_PW = sqrt(mean(sq_err_pair)),  # RMSE for `BM.median`
    .groups = "drop"  # Prevents adding group structure to the result
  )

# Reshape the data to a longer format
all_rmse_long <- rmse_summary1 %>%
  pivot_longer(
    cols = starts_with("rmse"),  # Columns to pivot (pairwise and benchmark correlations)
    names_to = "condition",      # New column for condition
    values_to = "rmse"    # New column for mse values
  )

# First, create a new variable combining trial_number and condition
plot_df <- all_rmse_long %>%
  mutate(
    method = case_when(
      condition == "rmse_PW" ~ "pairwise",
      condition == "rmse_BM" ~ "full model"
    ),
    label = paste0(trial_number, "_", method),
    method = factor(method, levels = c("pairwise", "full model")),  # control group order
    trial_number = as.factor(trial_number)
  ) %>% 
  mutate(rmse_rescaled = case_when(
    parameter %in% c("z", "t0") ~ rmse * 10,   # scale up
    TRUE ~ rmse
  ))
plot_df$label <- factor(plot_df$label,
                        levels = c("100_pairwise", "200_pairwise", "500_pairwise", "100_full model", "200_full model", "500_full model"))
plot_df$parameter <- factor(plot_df$parameter, levels = c("v1", "v2", "v3", "a1", "a2", "z", "t0"))

write.csv(plot_df, "Figure12_cov.csv",row.names = F)

# Define your custom colors
custom_colors <- c(
  "100_pairwise" = "#ADD8E6",  # light blue
  "200_pairwise" = "#4682B4",  # medium blue
  "500_pairwise" = "#00008B",  # dark blue
  "100_full model"     = "#FAB12F",  # light pink
  "200_full model"     = "#FA812F",  # medium red
  "500_full model"     = "#DD0303"   # dark red
)

# More formal legend labels
formal_labels <- c(
  "100_pairwise" = "n=100 Pairwise",
  "200_pairwise" = "n=200 Pairwise",
  "500_pairwise" = "n=500 Pairwise",
  "100_full model" = "n=100 Full model",
  "200_full model" = "n=200 Full model",
  "500_full model" = "n=500 Full model"
)

# Open a PNG device
png("rmse_plot_with_line_s2_cov.png", width = 1200, height = 800)

p <- ggplot(plot_df, aes(x = label, y = rmse_rescaled, fill = label)) +
  geom_bar(stat = "identity", width = 0.98) +
  facet_grid(.~parameter, switch = "x") +
  scale_fill_manual(values = custom_colors, name = "", labels=formal_labels) +
  labs(
    x = "Parameters",
    y = "RMSE(Main Scale)"
  ) +
  scale_y_continuous(
    limits = c(0, 0.3),                 # MAIN scale: 0–0.3
    breaks = seq(0, 0.3, by = 0.05),     # optional: main-scale ticks
    name = "RMSE (Main Scale)",
    sec.axis = sec_axis(
      transform = ~ . / 10,
      breaks = seq(0, 0.03, by = 0.005), # SMALL scale: 0–0.03
      name = "RMSE (Small scale)"
    ),
    expand = expansion(mult = c(0, 0))
  )+
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x = element_blank(),  # removes x-axis labels
    panel.background = element_blank(),
    panel.grid.major = element_blank(),
    # continuous axis line
    panel.spacing = unit(10.0, "pt"),
    # Y-axis ticks AND labels enabled
    axis.text.y  = element_text(size = 14),
    axis.ticks.y = element_line(color = "black", linewidth = 0.4),
    
    # keep only left and bottom axis lines
    axis.line.x = element_line(color = "black", linewidth =  0.4),
    axis.line.y = element_line(color = "black", linewidth =  0.4),
    # remove the top/right borders
    panel.border = element_blank(),
    # strip background clean
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.x = element_text(size = 14),
    legend.position = "bottom"
  )

p
# Now draw a vertical dashed line in npc coordinates.
# For equal-width facets, the separator between panel 5 and 6 is approx at x = 5/7.
# Adjust x_npc if panels have different widths.
x_npc <- 0.69  # 5 panels on left, separator after panel 5
grid.lines(
  x = unit(c(x_npc, x_npc), "npc"),
  y = unit(c(0.12, 0.98), "npc"),         # from near bottom to near top
  gp = gpar(lty = "dashed", lwd = 1, col = "black")
)
dev.off() 

#------------------------------------------------
# Figure 11: Full posterior SD vs. calibrated SD
#------------------------------------------------
cons_PW_df<- read.csv("s2.script/consensus_posterior_cov.csv", row.names = 1) %>% 
  select(-calib_mean, -cons_mean, -cons_sd)

results_dir = "s2.script/results_BM_s2"
results <- readRDS(file.path(results_dir, "results.rds"))
trials <- c(100, 200, 500)

select_cols <- c("parameter","parameter_set", "mean","trial_number", "true", "sd")

BW_df<- rbind(results[["v1"]][, select_cols],
              results[["v2"]][, select_cols],
              results[["v3"]][, select_cols],
              results[["a1"]][, select_cols],
              results[["a2"]][, select_cols],
              results[["w"]][, select_cols],
              results[["t0"]][, select_cols])

str(BW_df)
str(cons_PW_df)

BW_df$Trials <- BW_df$trial_number
BW_df$parameter_set <- as.integer(BW_df$parameter_set)
BW_df$parameter[BW_df$parameter == "w"] <- "z"
str(BW_df)

merged_df_sd <- merge(
  cons_PW_df,
  BW_df,
  by = c("parameter_set", "Trials", "parameter"),
  all = TRUE
) %>% 
  select(-mean, - true, -trial_number)

write.csv(merged_df_sd, "s2.script/Figure11_cov.csv")

str(merged_df_sd)
library(patchwork)

# z and t0 (small scale)
p_small <- ggplot(
  merged_df_sd %>% filter(Trials == "100", parameter %in% c("z", "t0")),
  aes(x = sd, y = calib_sd)
) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "red") +
  coord_cartesian(xlim = c(0, 0.06), ylim = c(0, 0.06)) +
  facet_wrap(~ parameter, nrow = 1) +
  theme_minimal(base_size = 14)

# other parameters (large scale)
p_large <- ggplot(
  merged_df_sd %>% filter(Trials == "100", !parameter %in% c("z", "t0")),
  aes(x = sd, y = calib_sd)
) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "red") +
  coord_cartesian(xlim = c(0, 0.6), ylim = c(0, 0.6)) +
  facet_wrap(~ parameter, nrow = 1) +
  theme_minimal(base_size = 14)

# combine
p_large | p_small + plot_layout(widths = c(2, 1)) 

# z and t0 (small scale)
p_small <- ggplot(
  merged_df_sd %>% filter(Trials == "200", parameter %in% c("z", "t0")),
  aes(x = sd, y = calib_sd)
) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "red") +
  coord_cartesian(xlim = c(0, 0.06), ylim = c(0, 0.06)) +
  facet_wrap(~ parameter, nrow = 1) +
  theme_minimal(base_size = 14)

# other parameters (large scale)
p_large <- ggplot(
  merged_df_sd %>% filter(Trials == "200", !parameter %in% c("z", "t0")),
  aes(x = sd, y = calib_sd)
) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "red") +
  coord_cartesian(xlim = c(0, 0.6), ylim = c(0, 0.6)) +
  facet_wrap(~ parameter, nrow = 1) +
  theme_minimal(base_size = 14)

# combine
p_large / p_small + plot_layout(widths = c(2, 1)) 

# z and t0 (small scale)
p_small <- ggplot(
  merged_df_sd %>% filter(Trials == "500", parameter %in% c("z", "t0")),
  aes(x = sd, y = calib_sd)
) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "red") +
  coord_cartesian(xlim = c(0, 0.06), ylim = c(0, 0.06)) +
  facet_wrap(~ parameter, nrow = 1) +
  theme_minimal(base_size = 14)

# other parameters (large scale)
p_large <- ggplot(
  merged_df_sd %>% filter(Trials == "500", !parameter %in% c("z", "t0")),
  aes(x = sd, y = calib_sd)
) +
  geom_point(alpha = 0.6, color = "blue") +
  geom_abline(intercept = 0, slope = 1,
              linetype = "dashed", color = "red") +
  coord_cartesian(xlim = c(0, 0.6), ylim = c(0, 0.6)) +
  facet_wrap(~ parameter, nrow = 1) +
  theme_minimal(base_size = 14)

# combine
p_large / p_small + plot_layout(widths = c(2, 1)) 

#-----------------------------
# Table 7: PW SD vs. Full SD
#-----------------------------

merged_df_sd <- read.csv("Figure11_cov.csv")

sd_table <- merged_df_sd %>% 
  group_by(parameter, Trials) %>% 
  summarise(SD_Full = round(mean(sd),3),
            SD_PW = round(mean(calib_sd),3)) 

write.csv(sd_table, "table7_cov.csv") 

sink("s2.script/SD_s2_table_cov.md")
print(knitr::kable(sd_table, format = "markdown"))
sink()
