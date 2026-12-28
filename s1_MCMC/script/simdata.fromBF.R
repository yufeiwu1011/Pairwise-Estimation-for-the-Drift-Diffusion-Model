
setwd("~/Study2")

#Set configuration
output_dir = "basic_DDM.New"
name = "basicDDM.setting1"
NTrials = c(100,200,500)
NSubj = 100

# Read all parameter files
params_100_s1 <- read.table("data_s1/true_parameters_100_s1.txt", sep = ",", header = FALSE)
params_200_s1 <- read.table("data_s1/true_parameters_200_s1.txt", sep = ",", header = FALSE)
params_500_s1 <- read.table("data_s1/true_parameters_500_s1.txt", sep = ",", header = FALSE)

# Set column names
colnames(params_100_s1) <- c("v1", "v2", "v3", "v4", "a", "z", "ndt")
colnames(params_200_s1) <- c("v1", "v2", "v3", "v4", "a", "z", "ndt")
colnames(params_500_s1) <- c("v1", "v2", "v3", "v4", "a", "z", "ndt")

# Read simulated data files (assuming they exist)
data_100_s1 <- read.table("data_s1/data_100_s1.txt", sep = ",",header = FALSE)
data_200_s1 <- read.table("data_s1/data_200_s1.txt", sep = ",",header = FALSE)  
data_500_s1 <- read.table("data_s1/data_500_s1.txt", sep = ",",header = FALSE)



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
      subject_params <- params_100_s1[subj, ]
      subject_data <- data_100_s1[((subj-1)*400 + 1):(subj*400), ]
    } else if (NumTrials == 200) {
      subject_params <- params_200_s1[subj, ]
      subject_data <- data_200_s1[((subj-1)*800 + 1):(subj*800), ]
    } else if (NumTrials == 500) {
      subject_params <- params_500_s1[subj, ]
      subject_data <- data_500_s1[((subj-1)*2000 + 1):(subj*2000), ]
    }
    
    # Create a named list with the parameters
    params <- list(
      v1 = subject_params$v1,
      v2 = subject_params$v2,
      v3 = subject_params$v3,
      v4 = subject_params$v4,
      a = subject_params$a,
      w = subject_params$z,   
      t0 = subject_params$ndt
    )
    
    # Recode condition columns
    cnd_v <- numeric(nrow(subject_data))
    
    for (i in 1:nrow(subject_data)) {
      if (subject_data[i, 2] == 1) {
        cnd_v[i] <- 1
      } else if (subject_data[i, 3] == 1) {
        cnd_v[i] <- 2
      } else if (subject_data[i, 4] == 1) {
        cnd_v[i] <- 3
      } else if (subject_data[i, 5] == 1) {
        cnd_v[i] <- 4
      }
    }
    
    # Create final data frame
    final_data <- data.frame(
      rt = subject_data[, 1],
      cnd_v = cnd_v,
      response = subject_data[, 6]
    )
    
    
    # Save as RDS (binary format for easy loading in R)
    saveRDS(params, file.path(trial_path, "params.rds"))
    
    # Save as text format for human readability
    sink(file.path(trial_path, "params.txt"))
    print(params)
    sink()
    
    write.table(final_data, file.path(trial_path, "data.dat"), col.names=F, row.names=F)
  }
}
cat("Parameter files created successfully for", NSubj, "subjects across all trial sizes!\n")
cat("Each subject has both params.rds (for programmatic use) and params.txt (for inspection)\n")

