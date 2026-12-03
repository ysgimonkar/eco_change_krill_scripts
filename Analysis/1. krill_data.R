#load libraries
library(tidyverse)
library(rnaturalearth)
library(suncalc)

#load data
#data includes krill species with their life stages only. samples identified upto Family/Genus level have been discarded.
dat1 <- read.csv("AADC-00099_26July2024_krill_only.csv")

#selecting data from the particular season
dat1 <- dat1 %>%
  filter(Season >= '2000-01' & Season <= '2013-14')

#remove the following months: sep/april/may
dat1 <- dat1 %>%
  filter(Month != 'September' & Month != 'April' & Month != 'May')

#factor month by levels
dat1$Month <- factor(dat1$Month, levels = c("October", "November", "December", "January", "February", "March"))

#crop the extents
dat1 <- dat1 %>%
  filter(Longitude >= 60 & Longitude <= 160 & Latitude <= -42 & Latitude >= -70)

#we discard observations which do not have a segment length of 5nm
dat1 <- dat1 %>%
  filter(Segment_Length == 5)

#group tow numbers by sets of 3 and only select observations with multiples of 3 
krill <- dat1 %>%
  mutate(col1 = as.integer(Segment_No./ 3.000001)) %>%
  group_by(Tow_Number, col1, Date, Year, Month, Season) %>%
  mutate(col2 = n()) %>%
  filter(col2 == 3) %>%
  summarise(Time = mean(as.numeric(hm(Time))),
            Longitude = mean(Longitude),
            Latitude = mean(Latitude),
            e.fri.a = sum(Euphausia.frigida),
            e.fri.c = sum(Euphausia.frigida.calyptopis),
            e.fri.f = sum(Euphausia.frigida.furcilia),
            e.lon.a = sum(Euphausia.longirostris),
            e.lon.c = sum(Euphausia.longirostris.calyptopis),
            e.lon.f = sum(Euphausia.longirostris.furcilia),
            e.sim.a = sum(Euphausia.similis),
            e.spi.a = sum(Euphausia.spinifera),
            e.spi.c = sum(Euphausia.spinifera.calyptopis),
            e.spi.f = sum(Euphausia.spinifera.furcilia),
            e.sup.a = sum(Euphausia.superba),
            e.sup.f1 = sum(Euphausia.superba.F1),
            e.sup.f2 = sum(Euphausia.superba.F2),
            e.sup.f3 = sum(Euphausia.superba.F3),
            e.sup.f4 = sum(Euphausia.superba.F4),
            e.sup.f5 = sum(Euphausia.superba.F5),
            e.sup.f6 = sum(Euphausia.superba.F6),
            e.sup.fur = sum(Euphausia.superba.furcilia),
            e.tri.a = sum(Euphausia.triacantha),
            e.tri.c = sum(Euphausia.triacantha.calyptopis),
            e.tri.f = sum(Euphausia.triacantha.furcilia),
            e.val.a = sum(Euphausia.vallentini),
            e.val.c = sum(Euphausia.vallentini.calyptopis),
            e.val.f = sum(Euphausia.vallentini.furcilia),
            t.gre.a = sum(Thysanoessa.gregaria),
            t.gre.c = sum(Thysanoessa.gregaria.calyptopis),
            t.gre.f = sum(Thysanoessa.gregaria.furcilia),
            t.mac.a = sum(Thysanoessa.macrura),
            t.mac.c1 = sum(Thysanoessa.macrura.C1),
            t.mac.c2 = sum(Thysanoessa.macrura.C2),
            t.mac.c3 = sum(Thysanoessa.macrura.C3),
            t.mac.cal = sum(Thysanoessa.macrura.calyptopis),
            t.mac.f1 = sum(Thysanoessa.macrura.F1),
            t.mac.f2 = sum(Thysanoessa.macrura.F2),
            t.mac.f3 = sum(Thysanoessa.macrura.F3),
            t.mac.f4 = sum(Thysanoessa.macrura.F4),
            t.mac.f5 = sum(Thysanoessa.macrura.F5),
            t.mac.f6 = sum(Thysanoessa.macrura.F6),
            t.mac.fur = sum(Thysanoessa.macrura.furcilia))%>%
  ungroup() 

# Function to determine day or night from character time and date
is_day_or_night <- function(lat, lon, time, date) {
  
  # Use only the time points that are present in the data (dat1$Time_num)
  hours <- floor(krill$Time / 3600)
  minutes <- floor((krill$Time %% 3600) / 60)
  time_points <- sprintf("%02d:%02d", hours, minutes)
  # Combine date and time into a single datetime object
  datetime <- as.POSIXct(paste(krill$Date, time_points), format = "%d-%b-%y %H:%M", tz = "UTC")
  
  # Parse the date part for sunlight calculations
  date_only <- as.Date(datetime)
  
  # Create a data frame for getSunlightTimes
  data <- data.frame(date = date_only, lat = krill$Latitude, lon = krill$Longitude)
  
  # Get sunrise and sunset times for the given date and location
  solar_times <- getSunlightTimes(data = data, keep = c("sunrise", "sunset"))
  
  # Convert sunrise and sunset times to POSIXct for comparison
  sunrise <- as.POSIXct(solar_times$sunrise, tz = "UTC")
  sunset <- as.POSIXct(solar_times$sunset, tz = "UTC")
  
  # Determine if it's day or night
  day_or_night <- ifelse(datetime >= sunrise & datetime <= sunset, "day", "night")
  return(day_or_night)
}

krill$dn <- is_day_or_night(lat = krill$Latitude, lon = krill$Longitude,
                           time = krill$Time, date = krill$Date)

#convert abundance to occurrence
krill[10:48] <- ifelse(krill[10:48] > 0, 1, 0)

#add start date column
krill$start_date <- as.Date("2000-10-01", format = "%Y-%m-%d")
krill$Date <- as.Date(krill$Date, format = "%d-%b-%y")

#difference of dates to get new column, days since start of the study
krill$dst <- as.numeric(difftime(krill$Date, krill$start_date, units = "days"))

# Function to calculate spring_date
get_spring_date <- function(date) {
  year <- as.numeric(format(date, "%Y"))
  month <- as.numeric(format(date, "%m"))
  
  # Determine the spring year
  if (month >= 10) {
    spring_year <- year
  } else if (month <= 3) {
    spring_year <- year - 1
  } else {
    return(NA)  # Return NA if not within the specified range
  }
  
  # Return October 1st of the spring year
  as.Date(paste0(spring_year, "-10-01"))
}

# Apply the function to create the spring_date column
krill$spring_date <- as.Date(sapply(krill$Date, get_spring_date))

#difference of dates to get new column, days since start of the study
krill$dsp <- as.numeric(difftime(krill$Date, krill$spring_date, units = "days"))

#remove unwanted columns
krill <- krill %>%
  select(-c(col1, Time, start_date, spring_date))

#combine data from all calyptopis and furcilia stages for E. superba and T. macrura
krill$e.sup.f <- pmax(krill$e.sup.f1, krill$e.sup.f2, krill$e.sup.f3, 
                              krill$e.sup.f4, krill$e.sup.f5, krill$e.sup.f6, krill$e.sup.fur)

krill$t.mac.c <- pmax(krill$t.mac.c1, krill$t.mac.c2, krill$t.mac.c3, krill$t.mac.cal) 

krill$t.mac.f <- pmax(krill$t.mac.f1, krill$t.mac.f2, krill$t.mac.f3, 
                      krill$t.mac.f4, krill$t.mac.f5, krill$t.mac.f6, krill$t.mac.fur)

#combine data from all stages for E. longirostris and E. spinifera
krill$e.lon <- pmax(krill$e.lon.a, krill$e.lon.c, krill$e.lon.f)

krill$e.spi <- pmax(krill$e.spi.a, krill$e.spi.c, krill$e.spi.f)

#rename data frame and reorder columns
krill_df <- krill[c(1:7,47, 49, 48, 8:10, 53:54, 18, 26, 28:32, 34:35, 51:52)]

#identify and remove the duplicate data
krill_df %>%
  group_by(Tow_Number, Longitude, Latitude) %>%
  count() %>%
  filter(n > 1)

krill_df <- krill_df %>%
  filter(Tow_Number != 365)

#save as RData
save(krill_df, file = "krill_df.RData")

