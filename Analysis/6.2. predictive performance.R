library(tidyverse)
library(dplyr)
library(ggplot2)
library(lubridate)
library(devtools)
library(caret)
library(jsonify)
library(Hmsc)
library(corrplot)
library(RColorBrewer)
library(doParallel)
library(knitr)

# load hmsc model and ancillary data
load("init_ancillary.RData")
load("hmsc_model.RData")

## predictive power to be run separately as a background job
fitSepTF$studyDesign$Tow_Number <- krill$Tow_Number
partition <- createPartition(fitSepTF, nfolds = 5, column = "Tow_Number")
fitSepTF$adaptNf <- rep(transient, fitSepTF$nr)
fitSepTF$verbose <- verbose

t1 <- Sys.time()
pr_preds <- pcomputePredictedValues(hM = fitSepTF, 
                                    partition = partition, 
                                    nParallel = 8, 
                                    verbose = fitSepTF$verbose, 
                                    nChains = 4)
t2 <- Sys.time()
tm <- difftime(t2, t1)
pr_mf <- evaluateModelFit(hM = fitSepTF, predY = pr_preds)

save(pr_mf, tm, file = "predictive_performance.RData")

# check performance for all species and life stages

for(i in 1:3){
  print(paste0(names(pr_mf[i]), " min_value = ", round(min(pr_mf[[i]]),2)))
  print(paste0(names(pr_mf[i]), " median_value = ", round(median(pr_mf[[i]]),2)))
  print(paste0(names(pr_mf[i]), " max_value = ", round(max(pr_mf[[i]]),2)))
}

species_names <- c(
  "Euphausia frigida (Adult Stage)", "Euphausia frigida (Calyptopis Stage)", "Euphausia frigida (Furcilia Stage)",
  "Euphausia longirostris", "Euphausia spinifera",
  "Euphausia superba (Adult Stage)",
  "Euphausia triacantha (Adult Stage)", "Euphausia triacantha (Furcilia Stage)",
  "Euphausia valentini (Adult Stage)", "Euphausia valentini (Calyptopis Stage)", "Euphausia valentini (Furcilia Stage)",
  "Thysanoessa gregaria (Adult Stage)", "Thysanoessa gregaria (Furcilia Stage)",
  "Thysanoessa macrura (Adult Stage)", "Thysanoessa macrura (Calyptopis Stage)", "Thysanoessa macrura (Furcilia Stage)"
)

for(i in 1:3){
  names(pr_mf[[i]]) <- species_names
  print(paste0(names(pr_mf[i])))
  print(round(pr_mf[[i]],2))
}




















