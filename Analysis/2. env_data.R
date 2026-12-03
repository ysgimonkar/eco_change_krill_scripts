#load libraries
library(ncdf4)
library(raster)
library(terra)
library(tidyverse)

# Specify the path to your NetCDF file
sst_nc <- "sst_025.nc"  
chl_nc <- "chl_025.nc" 
curr_nc <- "curr_025.nc"
talkos_nc <- "talkos_025.nc"

# Load the NetCDF file as a RasterBrick
sst_brick <- stack(sst_nc, varname = "tos")
chl_brick <- stack(chl_nc, varname = "chl")
curr_brick <- stack(curr_nc, varname = "curr")
talkos_brick <- stack(talkos_nc, varname = "talkos")

rm(list = c("sst_nc", "chl_nc", "curr_nc", "talkos_nc", "mld_nc"))

# Load krill data
load("krill_df.RData")

# Rename columns lon/lat
krill_df <- krill_df %>%
  rename(lon = Longitude,
         lat = Latitude)

# Locations with date
observations <- krill_df %>%
  dplyr::select(c(Date, lon, lat))

# Function to extract values for the given lon, lat, and date

extract_sst <- function(observations, sst_brick) {
  # Create a vector to hold extracted SST values
  sst_values <- numeric(nrow(observations))
  
  for (i in 1:nrow(observations)) {
    # Format the date to match the raster naming style
    observation_date <- observations$Date[i]
    formatted_date <- paste0("X", format(observation_date, "%Y.%m.%d"))
    
    # Find the layer index that corresponds to the formatted date
    layer_index <- which(names(sst_brick) == formatted_date)
    
    if (length(layer_index) == 0) {
      sst_values[i] <- NA  # Assign NA if the layer is not found
    } else {
      # Extract SST value for the specified lon and lat
      sst_value <- raster::extract(sst_brick[[layer_index]], observations[i,-1])  # Extract values for the coordinates
      sst_values[i] <- sst_value  # Store the extracted value    
    }
  }
  
  return(sst_values)
}

extract_chl <- function(observations, chl_brick) {
  # Create a vector to hold extracted CHL values
  chl_values <- numeric(nrow(observations))
  
  for (i in 1:nrow(observations)) {
    # Format the date to match the raster naming style
    observation_date <- observations$Date[i]
    formatted_date <- paste0("X", format(observation_date, "%Y.%m.%d"))
    
    # Find the layer index that corresponds to the formatted date
    layer_index <- which(names(chl_brick) == formatted_date)
    
    if (length(layer_index) == 0) {
      chl_values[i] <- NA  # Assign NA if the layer is not found
    } else {
      # Extract CHL value for the specified lon and lat
      chl_value <- raster::extract(chl_brick[[layer_index]], observations[i,-1])  # Extract values for the coordinates
      chl_values[i] <- chl_value  # Store the extracted value    
    }
  }
  
  return(chl_values)
}

extract_curr <- function(observations, curr_brick) {
  # Create a vector to hold extracted CHL values
  curr_values <- numeric(nrow(observations))
  
  for (i in 1:nrow(observations)) {
    # Format the date to match the raster naming style
    observation_date <- observations$Date[i]
    formatted_date <- paste0("X", format(observation_date, "%Y.%m.%d"))
    
    # Find the layer index that corresponds to the formatted date
    layer_index <- which(names(curr_brick) == formatted_date)
    
    if (length(layer_index) == 0) {
      curr_values[i] <- NA  # Assign NA if the layer is not found
    } else {
      # Extract CHL value for the specified lon and lat
      curr_value <- raster::extract(curr_brick[[layer_index]], observations[i,-1])  # Extract values for the coordinates
      curr_values[i] <- curr_value  # Store the extracted value    
    }
  }
  
  return(curr_values)
}

extract_talkos <- function(observations, talkos_brick) {
  # Create a vector to hold extracted CHL values
  talkos_values <- numeric(nrow(observations))
  
  for (i in 1:nrow(observations)) {
    # Format the date to match the raster naming style
    observation_date <- observations$Date[i]
    formatted_date <- paste0("X", format(observation_date, "%Y.%m.%d"))
    
    # Find the layer index that corresponds to the formatted date
    layer_index <- which(names(talkos_brick) == formatted_date)
    
    if (length(layer_index) == 0) {
      talkos_values[i] <- NA  # Assign NA if the layer is not found
    } else {
      # Extract CHL value for the specified lon and lat
      talkos_value <- raster::extract(talkos_brick[[layer_index]], observations[i,-1])  # Extract values for the coordinates
      talkos_values[i] <- talkos_value  # Store the extracted value    
    }
  }
  
  return(talkos_values)
}

# Extract  values
krill_df$sst <- extract_sst(observations, sst_brick)
krill_df$chl <- extract_chl(observations, chl_brick)
krill_df$curr <- extract_curr(observations, curr_brick)
krill_df$talkos <- extract_talkos(observations, talkos_brick)

#rearrange columns
krill <- krill_df[, c(1:7, 27:30, 8:10, 11:26)]

#remove NA values
krill <- na.omit(krill)

# Save the data
save(krill, file = "full_df.RData")












