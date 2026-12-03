#load libraries
library(ncdf4)
library(raster)
library(tidyverse)
library(jsonify)
library(Hmsc)
library(terra)
library(plotrix)

# Load HMSC model fit 
load("init_ancillary.RData")
load("hmsc_model.RData")

# Specify the path to your NetCDF file
sst_nc <- "sst_mon.nc"  
chl_nc <- "chl_mon.nc"
curr_nc <- "curr_mon.nc"
talkos_nc <- "talkos_mon.nc" 

# Load the NetCDF file as a RasterBrick
sst_brick <- stack(sst_nc, varname = "tos")
chl_brick <- stack(chl_nc, varname = "chl")
curr_brick <- stack(curr_nc, varname = "curr")
talkos_brick <- stack(talkos_nc, varname = "talkos")

rm(list = c("sst_nc", "chl_nc", "curr_nc", "talkos_nc"))

##### Full Study Period #####

# Take a mean of all values within a brick for full study period
sst_full <- calc(sst_brick, fun = mean, na.rm = TRUE)
chl_full <- calc(chl_brick, fun = mean, na.rm = TRUE)
curr_full <- calc(curr_brick, fun = mean, na.rm = TRUE)
talkos_full <- calc(talkos_brick, fun = mean, na.rm = TRUE)

# Add day/night, dsp and dst variables
dn_full <- raster(sst_full)
values(dn_full) <- as.factor("night")

dsp_full <- raster(sst_full)
values(dsp_full) <- 91 

dst_full <- raster(sst_full)
values(dst_full) <- 2464 #initial:456; final:4473; full:2464

# Add layer names
names(sst_full) <- "sst"
names(chl_full) <- "chl"
names(curr_full) <- "curr"
names(talkos_full) <- "talkos"
names(dn_full) <- "dn"
names(dsp_full) <- "dsp"
names(dst_full) <- "dst"

# Merge all the layers into a single stack
full_stack <- stack(sst_full, chl_full, curr_full, talkos_full, dn_full, dsp_full, dst_full)
full_stack <- rast(full_stack)
ext(full_stack) <- c(60, 160, -70, -42)
crs(full_stack) <- "EPSG:4326"

##########

##### Initial Period #####

# Take a mean of all values within a brick for initial study period
layer_dates <- as.Date(names(sst_brick), format = "X%Y.%m.%d")

start_date <- as.Date("2000-10-16")
end_date   <- as.Date("2003-03-16")

sst_brick_i <- sst_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]
chl_brick_i <- chl_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]
curr_brick_i <- curr_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]
talkos_brick_i <- talkos_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]

sst_initial <- calc(sst_brick_i, fun = mean, na.rm = TRUE)
chl_initial <- calc(chl_brick_i, fun = mean, na.rm = TRUE)
curr_initial <- calc(curr_brick_i, fun = mean, na.rm = TRUE)
talkos_initial <- calc(talkos_brick_i, fun = mean, na.rm = TRUE)

sst_initial <- rast(sst_initial)
chl_initial <- rast(chl_initial)
curr_initial <- rast(curr_initial)
talkos_initial <- rast(talkos_initial)

# Add day/night, dsp and dst variables
dn_initial <- rast(sst_initial)
values(dn_initial) <- as.factor("night")

dsp_initial <- rast(sst_initial)
values(dsp_initial) <- 91 

dst_initial <- rast(sst_initial)
values(dst_initial) <- 456 #initial:456; final:4473; full:2464

# Add layer names
names(sst_initial) <- "sst"
names(chl_initial) <- "chl"
names(curr_initial) <- "curr"
names(talkos_initial) <- "talkos"
names(dn_initial) <- "dn"
names(dsp_initial) <- "dsp"
names(dst_initial) <- "dst"

# Merge all the layers into a single stack
initial_stack <- c(sst_initial, chl_initial, curr_initial, talkos_initial, dn_initial, dsp_initial, dst_initial)
ext(initial_stack) <- c(60, 160, -70, -42)
crs(initial_stack) <- "EPSG:4326"

#########

##### Final Period #####

# Take a mean of all values within a brick for final study period
layer_dates <- as.Date(names(sst_brick), format = "X%Y.%m.%d")

start_date <- as.Date("2011-10-16")
end_date   <- as.Date("2014-03-16")

sst_brick_f <- sst_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]
chl_brick_f <- chl_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]
curr_brick_f <- curr_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]
talkos_brick_f <- talkos_brick[[which(layer_dates >= start_date & layer_dates <= end_date)]]

sst_final <- calc(sst_brick_f, fun = mean, na.rm = TRUE)
chl_final <- calc(chl_brick_f, fun = mean, na.rm = TRUE)
curr_final <- calc(curr_brick_f, fun = mean, na.rm = TRUE)
talkos_final <- calc(talkos_brick_f, fun = mean, na.rm = TRUE)

sst_final <- rast(sst_final)
chl_final <- rast(chl_final)
curr_final <- rast(curr_final)
talkos_final <- rast(talkos_final)

# Add day/night, dsp and dst variables
dn_final <- rast(sst_final)
values(dn_final) <- as.factor("night")

dsp_final <- rast(sst_final)
values(dsp_final) <- 91 

dst_final <- rast(sst_final)
values(dst_final) <- 4473 #initial:456; final:4473; full:2464

# Add layer names
names(sst_final) <- "sst"
names(chl_final) <- "chl"
names(curr_final) <- "curr"
names(talkos_final) <- "talkos"
names(dn_final) <- "dn"
names(dsp_final) <- "dsp"
names(dst_final) <- "dst"

# Merge all the layers into a single stack
final_stack <- c(sst_final, chl_final, curr_final, talkos_final, dn_final, dsp_final, dst_final)
ext(final_stack) <- c(60, 160, -70, -42)
crs(final_stack) <- "EPSG:4326"

#########

saveRDS(full_stack, "full_stack.rds")
saveRDS(initial_stack, "initial_stack.rds")
saveRDS(final_stack, "final_stack.rds")
save(fitSepTF, file = "hmsc_model.RData")


