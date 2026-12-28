
setwd("~/Study2")

#Set configuration
output_dir = "basic_DDM.New"
name = "basicDDM.setting2"
NTrials = c(100, 200, 500)
NSubj = 100

# Read all parameter files
params_100 <- read.table("data_s2/true_parameters_100_s2.txt", sep = ",", header = FALSE)
params_200 <- read.table("data_s2/true_parameters_200_s2.txt", sep = ",", header = FALSE)
params_500 <- read.table("data_s2/true_parameters_500_s2.txt", sep = ",", header = FALSE)

# Set column names
colnames(params_100) <- c("v1", "v2", "v3", "a1", "a2", "z", "ndt")
colnames(params_200) <- c("v1", "v2", "v3", "a1", "a2", "z", "ndt")
colnames(params_500) <- c("v1", "v2", "v3", "a1", "a2", "z", "ndt")

# Read simulated data files (assuming they exist)
data_100_s2 <- read.table("data_s2/data_100_s2.txt", sep = ",",header = FALSE)
data_200_s2 <- read.table("data_s2/data_200_s2.txt", sep = ",",header = FALSE)  
data_500_s2 <- read.table("data_s2/data_500_s2.txt", sep = ",",header = FALSE)


# Create main directory
dir.create(file.path(output_dir, name), recursive = TRUE, showWarnings = FALSE)


for (subj in 1:NSubj) {
  
  base_path <- file.path(output_dir, name, formatC(subj, width = 4, flag = "0"))
  dir.create(base_path, recursive = TRUE, showWarnings = FALSE)
  
  for (NumTrials in NTrials) { 
    trial_path <- file.path(base_path, as.character(NumTrials))
    dir.create(trial_path, recursive = TRUE, showWarnings = FALSE)
    
    # Get parameters for this subject and trial size
    if (NumTrials == 100) {
      subject_params <- params_100[subj, ]
      subject_data <- data_100_s2[((subj-1)*600 + 1):(subj*600), ]
    } else if (NumTrials == 200) {
      subject_params <- params_200[subj, ]
      subject_data <- data_200_s2[((subj-1)*1200 + 1):(subj*1200), ]
    } else if (NumTrials == 500) {
      subject_params <- params_500[subj, ]
      subject_data <- data_500_s2[((subj-1)*3000 + 1):(subj*3000), ]
    }
    
    # Create a named list with the parameters
    params <- list(
      v1 = subject_params$v1,
      v2 = subject_params$v2,
      v3 = subject_params$v3,
      a1 = subject_params$a1,
      a2 = subject_params$a2,
      w = subject_params$z,  
      t0 = subject_params$ndt
      
    )
    
    # Save as RDS (binary format for easy loading in R)
    saveRDS(params, file.path(trial_path, "params.rds"))
    
    # Save as text format for human readability
    sink(file.path(trial_path, "params.txt"))
    print(params)
    sink()
    
    # Process the simulated data
    # Extract only the relevant rows (remove padding)
    n_actual_rows <- NumTrials * 6  # 6 conditions
    subject_data_actual <- subject_data[1:n_actual_rows, ]
    
    # Recode condition columns
    cnd_a <- numeric(n_actual_rows)
    cnd_v <- numeric(n_actual_rows)
    
    for (i in 1:n_actual_rows) {
      if (subject_data_actual[i, 2] == 1) {
        cnd_a[i] <- 1
        cnd_v[i] <- 1
      } else if (subject_data_actual[i, 3] == 1) {
        cnd_a[i] <- 1
        cnd_v[i] <- 2
      } else if (subject_data_actual[i, 4] == 1) {
        cnd_a[i] <- 1
        cnd_v[i] <- 3
      } else if (subject_data_actual[i, 5] == 1) {
        cnd_a[i] <- 2
        cnd_v[i] <- 1
      } else if (subject_data_actual[i, 6] == 1) {
        cnd_a[i] <- 2
        cnd_v[i] <- 2
      }else if (subject_data_actual[i, 7] == 1) {
        cnd_a[i] <- 2
        cnd_v[i] <- 3
      }
    }
    
    
    # Create final data frame
    final_data <- data.frame(
      rt = subject_data_actual[, 1],
      cnd_a = cnd_a,
      cnd_v = cnd_v,
      response = subject_data_actual[, 8]
    )
    
    write.table(final_data, file.path(trial_path, "data.dat"), col.names=F, row.names=F)
  }
}
cat("Parameter files created successfully for", NSubj, "subjects across all trial sizes!\n")
cat("Each subject has both params.rds (for programmatic use) and params.txt (for inspection)\n")

