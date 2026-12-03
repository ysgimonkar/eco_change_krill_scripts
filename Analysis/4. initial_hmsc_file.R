# Loading libraries
library(tidyverse)
library(dplyr)
library(ggplot2)
library(lubridate)
library(devtools)
# install_github("hmsc-r/HMSC", dependencies = TRUE)
library(Hmsc)
library(jsonify)
library(caret)
library(corrplot)

set.seed(69)
##################### Data wrangling for HMSC #################
options(scipen = 999)
load("data_pp_hmsc.RData")

S = krill[,c(9, 6:7)] #id/lon/lat
X = krill[,c(10:16)] #sst/chl/curr/talkos/dn/dsp/dst
Y = krill[,17:32] #sps

Y = as.matrix(Y)

XFormula <- ~ sst + chl + poly(curr, degree = 2, raw = TRUE) + talkos +  dn + poly(dsp, degree = 2, raw = TRUE) + dst 

# Loading libraries
library(tidyverse)
library(dplyr)
library(ggplot2)
library(lubridate)
library(devtools)
# install_github("hmsc-r/HMSC", dependencies = TRUE)
library(Hmsc)
library(jsonify)
library(caret)
library(corrplot)

set.seed(69)

##################### Data wrangling for HMSC #################
options(scipen = 999)

load("data_pp_hmsc.RData")

# assign variables
S = krill[,c(9, 6:7)] #id/lon/lat
X = krill[,c(10:16)] #sst/chl/curr/talkos/log_mld/dn/dsp/dst
Y = krill[,17:32] #sps

# convert Y to a matrix
Y = as.matrix(Y)

# defining hmsc formula
XFormula <- ~ sst + chl + poly(curr, degree = 2, raw = TRUE) + 
  talkos +  dn + poly(dsp, degree = 2, raw = TRUE) + dst 

# study design
sdes <- data.frame(sample = as.factor(1:length(S$lon)))

# latent variable
rL <- Hmsc::HmscRandomLevel(units = sdes$sample)

# abundance to occurrence (in case if any)
Ypa = 1*(Y > 0)

# hmsc model
mod <- Hmsc(Y = Ypa, XData = X, XFormula = XFormula,
            distr = "probit", studyDesign = sdes,
            ranLevels = list("sample" = rL))

# model parameterisations
nChains = 4 
thin = 100 
nSamples = 2000 
verbose = 10000
transient = ceiling(0.5*nSamples*thin) 

init_obj = sampleMcmc(mod, samples=nSamples, thin=thin,
                      transient=transient, nChains=nChains,
                      verbose=verbose, engine="HPC")
init_file_path = file.path(getwd(), "init_file.rds")
saveRDS(to_json(init_obj), file=init_file_path)

save(krill, mod, nChains, nSamples, thin, transient, verbose,
     file = "init_ancillary.RData")























