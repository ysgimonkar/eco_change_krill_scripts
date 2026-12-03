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

# combine 4 hmsc chains and save
chainList = vector("list", nChains)
for(cInd in 1:nChains){
  chain_file_path = file.path(getwd(), sprintf("post_chain%.2d_file.rds", cInd-1))
  chainList[[cInd]] = from_json(readRDS(file = chain_file_path)[[1]])[[1]]
}

fitSepTF = importPosteriorFromHPC(mod, chainList, nSamples, thin, transient)

save(fitSepTF, file = "hmsc_model.RData")

# load hmsc model and ancillary files
load("init_ancillary.RData")
load("hmsc_model.RData")

###### model diagnostics #####
# psrf
m1_post = convertToCodaObject(fitSepTF, spNamesNumbers = c(T,F), covNamesNumbers = c(T,F))
m1_psrf.beta = gelman.diag(m1_post$Beta,multivariate=FALSE)$psrf
summary(m1_psrf.beta) # min = ~1; max = 1.1
hist(m1_psrf.beta)
row.names(m1_psrf.beta)[112]
which(m1_psrf.beta[, "Upper C.I."] > 1.1)

# ess
m1_ess.beta <- effectiveSize(m1_post$Beta)
summary(m1_ess.beta) # ~8000
hist(m1_ess.beta)
which(m1_ess.beta < 200)

# trace plots
plot(m1_post$Beta[, c(112,120, 122,130)])

# computing waic
waic <- computeWAIC(fitSepTF, ghN = 11, byColumn = FALSE)
waic

## explanatory power
ex_preds <- computePredictedValues(fitSepTF)
ex_mf <- evaluateModelFit(hM = fitSepTF, predY = ex_preds)
# save(ex_mf, file = "explanatory_performance.RData")
ex_mf
for(i in 1:3){
  print(paste0(names(ex_mf[i]), " min_value = ", round(min(ex_mf[[i]]),5)))
  print(paste0(names(ex_mf[i]), " mean_value = ", round(mean(ex_mf[[i]]),5)))
  print(paste0(names(ex_mf[i]), " max_value = ", round(max(ex_mf[[i]]),5)))
}







