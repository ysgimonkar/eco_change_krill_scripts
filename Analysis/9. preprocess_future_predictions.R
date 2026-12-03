#load libraries
library(ncdf4)
library(raster)
library(tidyverse)
library(terra)

##### +2C global warming conditions #####

# Specify the path to your NetCDF file
sst_nc <- "sst_585_40.nc"  
chl_nc <- "chl_585_40.nc"
curr_nc <- "curr_585_40.nc"
talkos_nc <- "talkos_585_40.nc" 

# Load the NetCDF file as a RasterBrick
sst_brick <- rast(sst_nc, subds = "tos")
chl_brick <- rast(chl_nc, subds = "chl")
curr_brick <- rast(curr_nc, subds = "curr")
talkos_brick <- rast(talkos_nc, subds = "talk")

rm(list = c("sst_nc", "chl_nc", "curr_nc", "talkos_nc"))

# Take a mean of all values within a brick for full study period
sst_40 <- mean(sst_brick, na.rm = TRUE)
chl_40 <- mean(chl_brick, na.rm = TRUE)
curr_40 <- mean(curr_brick, na.rm = TRUE)
talkos_40 <- mean(talkos_brick, na.rm = TRUE)

# Add day/night, dsp and dst variables
dn_40 <- rast(sst_40)
values(dn_40) <- as.factor("night")

dsp_40 <- rast(sst_40)
values(dsp_40) <- 91 

dst_40 <- rast(sst_40)
values(dst_40) <- 4930 

# Add layer names
names(sst_40) <- "sst"
names(chl_40) <- "chl"
names(curr_40) <- "curr"
names(talkos_40) <- "talkos"
names(dn_40) <- "dn"
names(dsp_40) <- "dsp"
names(dst_40) <- "dst"

# Merge all the layers into a single stack
ssp585_40 <- c(sst_40, chl_40, curr_40, talkos_40, dn_40, dsp_40, dst_40)
ext(ssp585_40) <- ext(60, 160, -70, -42)
crs(ssp585_40) <- "EPSG:4326"

##########

saveRDS(ssp585_40, "ssp585_40.rds")

##### +4C global warming conditions #####

# Specify the path to your NetCDF file
sst_nc <- "sst_585_80.nc"  
chl_nc <- "chl_585_80.nc"
curr_nc <- "curr_585_80.nc"
talkos_nc <- "talkos_585_80.nc" 

# Load the NetCDF file as a RasterBrick
sst_brick <- rast(sst_nc, subds = "tos")
chl_brick <- rast(chl_nc, subds = "chl")
curr_brick <- rast(curr_nc, subds = "curr")
talkos_brick <- rast(talkos_nc, subds = "talk")

rm(list = c("sst_nc", "chl_nc", "curr_nc", "talkos_nc"))

# Take a mean of all values within a brick for full study period
sst_80 <- mean(sst_brick, na.rm = TRUE)
chl_80 <- mean(chl_brick, na.rm = TRUE)
curr_80 <- mean(curr_brick, na.rm = TRUE)
talkos_80 <- mean(talkos_brick, na.rm = TRUE)

# Add day/night, dsp and dst variables
dn_80 <- rast(sst_80)
values(dn_80) <- as.factor("night")

dsp_80 <- rast(sst_80)
values(dsp_80) <- 91 

dst_80 <- rast(sst_80)
values(dst_80) <- 4930 

# Add layer names
names(sst_80) <- "sst"
names(chl_80) <- "chl"
names(curr_80) <- "curr"
names(talkos_80) <- "talkos"
names(dn_80) <- "dn"
names(dsp_80) <- "dsp"
names(dst_80) <- "dst"

# Merge all the layers into a single stack
ssp585_80 <- c(sst_80, chl_80, curr_80, talkos_80, dn_80, dsp_80, dst_80)
ext(ssp585_80) <- ext(60, 160, -70, -42)
crs(ssp585_80) <- "EPSG:4326"

##########

saveRDS(ssp585_80, "ssp585_80.rds")

###############







