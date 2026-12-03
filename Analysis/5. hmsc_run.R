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
library(doParallel)

#create virtual environment
options(scipen = 999)

system_python = "/usr/bin/python3"
system2(system_python, "--version")

system2(system_python, "-m venv hmsc-venv")

python = file.path(getwd(), "hmsc-venv", "bin", "python")  # for Linux
system2(python, "--version")

package_path = file.path(getwd(), "..", "..")
system2(python, "-m pip install --upgrade pip")
system2(python, paste("-m pip install", shQuote(package_path)))

Sys.setenv(TF_CPP_MIN_LOG_LEVEL=3)  # reduce debug output from tensorflow
system2(python, "-c \"import tensorflow as tf; print(tf.constant(1))\"")
system2(python, "-c \"import hmsc\"")

#set parameters
nChains = 4
thin = 100 
nSamples = 2000 
verbose = 10000
transient = ceiling(0.5*nSamples*thin)

#load init file
init_file_path = file.path(getwd(), "init_file.rds")

#create list of chain arguments
chain_cmd_args_list = vector("list", nChains)
for(cInd in 1:nChains){
  chain_file_path = file.path(getwd(), sprintf("post_chain%.2d_file.rds", cInd-1))
  chain_cmd_args = paste("-m hmsc.run_gibbs_sampler",
                         "--input", shQuote(init_file_path),
                         "--output", shQuote(chain_file_path),
                         "--samples", nSamples,
                         "--transient", transient,
                         "--thin", thin,
                         "--verbose", verbose,
                         "--chain", cInd-1)
  cat(paste(shQuote(python), chain_cmd_args), "\n")
  chain_cmd_args_list[[cInd]] = chain_cmd_args
}

#parallel process using the PSOCK method
cores <- detectCores()
cl <- parallel::makePSOCKcluster(cores)

clusterEvalQ(cl, {
  library(doParallel)
})

clusterExport(cl, c("python", "chain_cmd_args_list"))

run_chain <- function(cmd_args) {
  system2(python, cmd_args)
}

t1 <- Sys.time()
parLapply(cl, chain_cmd_args_list, run_chain)
t2 <- Sys.time()
tm <- difftime(t2, t1)
stopCluster(cl)

save(tm, file = "time.RData")













