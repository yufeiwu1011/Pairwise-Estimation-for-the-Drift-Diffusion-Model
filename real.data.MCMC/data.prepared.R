library(readr)
library(rtdists)
library(tidyverse)

setwd("~/Study2/basic_DDM.New")
data_dir <- "real.data.revision"
data <- rr98

#Step 1: exclude the rt <0.2 and rt >2.5

data1 <- filter(data, rt>=0.2 & rt <=2.5)
data1

count <- data1 %>% 
  group_by(id, instruction, strength) %>% 
  summarise(n = n())
write.csv(count,"real.data.revision/count.csv")

ggplot(count, aes(x = strength, y = n,color = instruction)) +
  geom_line()+
  facet_wrap(~id)

for (subj in c("jf", "kr", "nh")) {
  dir.create(file.path(data_dir, subj), recursive = TRUE, showWarnings = FALSE)
  write.csv(filter(data1, id == subj),
            file.path(data_dir, subj, "data.csv"), row.names = FALSE)
}

# data_jf <- data1 %>% 
#   filter(id == "jf")
# write.csv(data_jf, file.path(data_dir, "jf","data.csv") , row.names = FALSE)
# 
# data_kr <- data1 %>% 
#   filter(id == "kr")
# write.csv(data_kr, file.path(data_dir, "kr","data.csv") , row.names = FALSE)
# 
# data_nh <- data1 %>% 
#   filter(id == "nh")
# write.csv(data_nh, file.path(data_dir, "nh","data.csv") , row.names = FALSE)
