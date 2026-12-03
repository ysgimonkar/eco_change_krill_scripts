# Loading packages
install_github("hmsc-r/HMSC", dependencies = TRUE)

# Loading libraries
library(tidyverse)
library(dplyr)
library(ggplot2)
library(lubridate)
library(devtools)
library(Hmsc)
library(jsonify)
library(caret)
library(corrplot)

##################### Data wrangling for HMSC #################

load("full_df.RData")

#plot variables against each other
plot(krill[c(8:14)])

#plot histogram of continuous variables
par(mfrow = c(1,5))
for(i in 8:12){
  hist(krill[[i]], breaks = 50, main = paste("Histogram of" , names(krill[i])), xlab = names(krill[i]))
}
par(mfrow = c(1,1))

#plot variables against each other
plot(krill[c(8:14)])

#plot histogram of continuous variables
par(mfrow = c(1,4))
for(i in 8:11){
  hist(krill[[i]], breaks = 50, main = paste("Histogram of" , names(krill[i])), xlab = names(krill[i]))
}
par(mfrow = c(1,1))

# add intercept and id columns
krill  <- add_column(krill, intercept = 1, .before = "sst")
krill <- add_column(krill, id = 1:length(krill$intercept), .after = "intercept")

#convert dn to factor
krill$dn <- as.factor(krill$dn)

# save processed data for hmsc processing
save(krill, file = "data_pp_hmsc.RData")
