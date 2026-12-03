# load libraries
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
library(rnaturalearth)
library(raster)
library(sf)
library(ggspatial)
library(cowplot)
library(rasterVis)
library(paletteer)
library(terra)
library(gridExtra)
library(rasterVis)
library(grid)
library(RColorBrewer)
library(orsifronts)
library(reshape2)
library(abind)
library(quantreg)

# Figure 1: Study Area 
load("data_pp_hmsc.RData")

world_sf <- ne_countries(scale = "medium", returnclass = "sf")
world_sp <- as(world_sf, "Spatial")
extent_crop <- extent(55, 165, -70, -40)
world_crop <- crop(world_sp, extent_crop)

world_sf <- st_as_sf(world_crop)
bbox <- st_bbox(world_sf)

cols <- colorRampPalette(c("gold", "orange", "red", "#4C0018"))(15)

data("orsifronts")

ltys <- c(1, 2, 3, 4)
labels <- c("saf", "pf", "saccf", "sbdy")
ltys <- ltys[seq_along(labels)]
orsi_sf <- st_as_sf(orsifronts)

ltys <- c(1, 2, 3, 4)  # solid, dashed, dotted, dotdash, longdash, twodash

orsi_sf$front <- factor(
  orsi_sf$front,
  levels = c("saf", "pf", "saccf", "sbdy")
)
fronts_plot <- orsi_sf %>% 
  filter(front %in% c("saf", "pf", "saccf", "sbdy"))

fig_1 <- ggplot() +
  geom_sf(data = world_sf, fill = "grey90", color = "black") +
  geom_point(data = krill, aes(x = lon, y = lat, color = as.factor(Year)), size = 0.25) +
  geom_sf(data = fronts_plot, aes(linetype = front), color = "white", linewidth = 0.6) +
  labs(x = "Longitude", y = "Latitude") +
  coord_sf(
    xlim = c(bbox["xmin"], bbox["xmax"]),
    ylim = c(bbox["ymin"], bbox["ymax"]),
    expand = FALSE
  ) +
  scale_linetype_manual(name = "Fronts", values = ltys, labels = c("SAF", "PF", "SACCF", "SBDY")) + 
  scale_y_continuous(breaks = seq(-70, -40, by = 10)) + 
  scale_color_manual(values = cols, name = "Sampling Years") +
  guides(color = guide_legend(ncol = 2,override.aes = list(size = 2)),
         linetype = guide_legend(ncol = 2,override.aes = list(color = "black"))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "#1b91d1"),
        axis.title = element_text(size = 12),
        legend.spacing.y = unit(0, "cm"),
        legend.key = element_rect(fill = "white", color = NA))
ggsave("Figure 1.tiff", plot = fig_1, width = 16, height = 9, units = "cm", dpi = 600)

# Figure 2: Variance Partition
load("init_ancillary.RData")
load("hmsc_model.RData")

VP = computeVariancePartitioning(fitSepTF, group = c(1,1,2,3,3,4,5,6,6,7), 
                                 groupnames = c("sst","chl", "curr", "talkos", "dn", "dsp", "dst"))

ng = dim(VP$vals)[1]
var_names <- c("Sea Surface Temperature", "Surface Chlorophyll-a Concentration",
               "Surface Current Intensity", "Total Surface Alkalinity", "Diel Vertical Migration",
               "No. of Days since Spring", "No. of Days since Start of Study", "Random Effect")
leg = var_names
means = round(100 * rowMeans(VP$vals), 1)
for (i in 1:ng) {
  leg[i] = paste(leg[i], " (mean = ", toString(means[i]),
                 ")", sep = "")}

tiff("Figure 2.tiff", width = 30, height = 14, units = "cm", res = 600)
par(mar = c(4.5, 10.5, 1, 24))
cols = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#a6d854", "#FFD92F", "#e5c494",  "#B3B3B3")
ord <- c(2,3,1,4,5,6,8,7,10,11,9,13,12,15,16,14)
vals_ordered <- 100 * VP$vals[,ord]
labels <- colnames(VP$vals)
labels_ordered <- labels[ord]
sps_labels = c("E.frigida (c)", "E.frigida (f)", "E.frigida (a)", 
           "E. longirostris", "E. spinifera", 
           "E.superba (a)", 
           "E.triacantha (f)","E.triacantha (a)", 
           "E.vallentini (c)", "E.vallentini (f)","E.vallentini (a)", 
           "T.gregaria (f)","T.gregaria (a)", 
           "T.macrura (c)", "T.macrura (f)", "T.macrura (a)")
vals_rev <- vals_ordered[, rev(seq_len(ncol(vals_ordered)))]
sps_labels_rev <- rev(sps_labels)
bp <- barplot(vals_rev, xlab= "Variance explained (%)", ylab = "", las = 1, col = cols, cex.axis = 1, cex.lab = 1.5, horiz = TRUE, names.arg = sps_labels_rev)
mtext("Species", side = 2, line = 8, cex = 1.5)

legend(x = par("usr")[2] + 5,
       y = par("usr")[4],
       legend = leg,
       fill = cols,
       xpd = NA,
       bty = "n",
       cex = 1)

dev.off() 

## summary table for covariates
vp_summary <- data.frame(
  Covariate = var_names,
  Mean = round(apply(VP$vals, 1, mean) * 100, 1),
  Min = round(apply(VP$vals, 1, min) * 100, 1),
  Max = round(apply(VP$vals, 1, max) * 100, 1)
)
vp_summary$Range <- paste0(vp_summary$Min, " – ", vp_summary$Max)
vp_table <- vp_summary[, c("Covariate", "Mean", "Range")]
print(vp_table, row.names = FALSE)

## summary table for species
species_contributions <- t(round(VP$vals * 100, 1))
species_contributions[ord,]

# Figure 3: Partial Response Plots
species_names <- c(
  "Euphausia frigida (Adult Stage)", "Euphausia frigida (Calyptopis Stage)", "Euphausia frigida (Furcilia Stage)",
  "Euphausia longirostris", "Euphausia spinifera",
  "Euphausia superba (Adult Stage)",
  "Euphausia triacantha (Adult Stage)", "Euphausia triacantha (Furcilia Stage)",
  "Euphausia vallentini (Adult Stage)", "Euphausia vallentini (Calyptopis Stage)", "Euphausia vallentini (Furcilia Stage)",
  "Thysanoessa gregaria (Adult Stage)", "Thysanoessa gregaria (Furcilia Stage)",
  "Thysanoessa macrura (Adult Stage)", "Thysanoessa macrura (Calyptopis Stage)", "Thysanoessa macrura (Furcilia Stage)"
)

load("hmsc_model.RData")

rm(list = setdiff(ls(), c("fitSepTF", "sst", "chl", "curr", "talkos", "dv", "dsp", "dst")))

sdes <- data.frame(sample = as.factor(1:15))
## ngrid specifies which species 
Gradient<-constructGradient(fitSepTF, focalVariable = "sst", ngrid = 15, non.focalVariables = list(chl = list(1), curr = list(1), talkos = list(1), dn = list(1), dsp = list(1), dst = list(1)))
Gradient<-constructGradient(fitSepTF, focalVariable = "chl", ngrid = 15, non.focalVariables = list(sst = list(1), curr = list(1), talkos = list(1), dn = list(1), dsp = list(1), dst = list(1)))
Gradient<-constructGradient(fitSepTF, focalVariable = "curr", ngrid = 15, non.focalVariables = list(sst = list(1), chl = list(1), talkos = list(1), dn = list(1), dsp = list(1), dst = list(1)))
Gradient<-constructGradient(fitSepTF, focalVariable = "talkos", ngrid = 15, non.focalVariables = list(sst = list(1), chl = list(1), curr = list(1), dn = list(1), dsp = list(1), dst = list(1)))
Gradient<-constructGradient(fitSepTF, focalVariable = "dsp", ngrid = 15, non.focalVariables = list(sst = list(1), chl = list(1), curr = list(1), talkos = list(1), dn = list(1), dst = list(1)))
Gradient<-constructGradient(fitSepTF, focalVariable = "dst", ngrid = 15, non.focalVariables = list(sst = list(1), chl = list(1), curr = list(1), talkos = list(1), dn = list(1), dsp = list(1)))

predY = predict(fitSepTF, XData=Gradient$XDataNew, studyDesign=sdes,
                ranLevels=fitSepTF$rL, expected=TRUE)


sdes2 <- data.frame(sample = as.factor(1:2)) 
Gradient<-constructGradient(fitSepTF, focalVariable = "dn", ngrid = 15, non.focalVariables = list(sst = list(1), chl = list(1), curr = list(1), talkos = list(1), dsp = list(1)))

predY = predict(fitSepTF, XData=Gradient$XDataNew, studyDesign=sdes2,
                ranLevels=fitSepTF$rL, expected=TRUE)


hM = fitSepTF
Gradient = Gradient
measure = "Y"
index = 16
xlabel = NULL
ylabel = NULL
q = c(0.025, 0.5, 0.975)
yshow = NA
showData = TRUE
jigger = 0
cicol = rgb(0,0,1,alpha=.5)
showPosteriorSupport = TRUE
pointcol = "lightgrey"

sst_names <- c("Sea Surface Temperature", "Surface Chlorophyll-a Concentration",
                "Surface Current Intensity", "Total Surface Alkalinity", "Diel Vertical Migration",
                "No. of Days since Spring", "No. of Days since Start of Study")
switch(class(hM$X)[1L], matrix = {xlabel = sst_names[[1]]})

chl_names <- c("Surface Chlorophyll-a Concentration", "Sea Surface Temperature", 
               "Surface Current Intensity", "Total Surface Alkalinity", "Diel Vertical Migration",
               "No. of Days since Spring", "No. of Days since Start of Study")
switch(class(hM$X)[1L], matrix = {xlabel = chl_names[[1]]})

curr_names <- c("Surface Current Intensity", "Sea Surface Temperature", "Surface Chlorophyll-a Concentration",
                "Total Surface Alkalinity", "Diel Vertical Migration",
                "No. of Days since Spring", "No. of Days since Start of Study")
switch(class(hM$X)[1L], matrix = {xlabel = curr_names[[1]]})

talkos_names <- c("Total Surface Alkalinity", "Sea Surface Temperature", "Surface Chlorophyll-a Concentration",
                  "Surface Current Intensity", "Diel Vertical Migration",
                  "No. of Days since Spring", "No. of Days since Start of Study")
switch(class(hM$X)[1L], matrix = {xlabel = talkos_names[[1]]})

dv_names <- c("Diel Vertical Migration", "Sea Surface Temperature", "Surface Chlorophyll-a Concentration",
              "Surface Current Intensity", "Total Surface Alkalinity", 
              "No. of Days since Spring", "No. of Days since Start of Study")
switch(class(hM$X)[1L], matrix = {xlabel = dv_names[[1]]})

dsp_names <- c("No. of Days since Spring", "Sea Surface Temperature", "Surface Chlorophyll-a Concentration",
               "Surface Current Intensity", "Total Surface Alkalinity", "Diel Vertical Migration",
               "No. of Days since Start of Study")
switch(class(hM$X)[1L], matrix = {xlabel = dsp_names[[1]]})

dst_names <- c("No. of Days since Start of Study", "Sea Surface Temperature", "Surface Chlorophyll-a Concentration",
               "Surface Current Intensity", "Total Surface Alkalinity", "Diel Vertical Migration",
               "No. of Days since Spring")
switch(class(hM$X)[1L], matrix = {xlabel = dst_names[[1]]})


switch(class(hM$X)[1L],
       matrix = {
         xx = Gradient$XDataNew[, 1]
       },
       list = {
         if (measure == "Y") {
           xx = Gradient$XDataNew[[index]][, 1]
         } else {
           xx = Gradient$XDataNew[[1]][, 1]
         }
       }
)

ngrid = length(xx)

if (measure == "Y") {
  tmp = abind(predY, along = 3)
  Pr = mean(tmp[ngrid,index,]>tmp[1,index,])
  qpred = apply(tmp, c(1, 2), quantile,
                probs = q, na.rm=TRUE)
  qpred = qpred[, , index]
  if(is.null(ylabel)){
    ylabel = hM$spNames[[index]]
  }
}

lo = qpred[1, ]
hi = qpred[3, ]
me = qpred[2, ]

lo1 = min(lo, yshow, na.rm = TRUE)
hi1 = max(hi, yshow, na.rm = TRUE)

if(showData){
  switch(class(hM$X)[1L],
         matrix = {
           XDatacol = which(colnames(Gradient$XDataNew)[[1]]==colnames(hM$XData))
         },
         list = {
           XDatacol = which(colnames(Gradient$XDataNew[[1]])[[1]]==colnames(hM$XData[[1]]))
         }
  )
  if (measure == "Y") {
    pY = hM$Y[,index]
  }
  if (!is.numeric(pY))
    pY <- as.numeric(pY)
  
  switch(class(hM$X)[1L],
         matrix = {
           pX = hM$XData[,XDatacol]
         },
         list = {
           pX = hM$XData[[1]][,XDatacol]
         }
  )
  
  hi1 <- max(hi1, max(pY, na.rm = TRUE))
  lo1 <- min(lo1, min(pY, na.rm = TRUE))
}

dataToPlot = cbind(pX,pY)

df <- data.frame(
  x = xx,
  mean = qpred[2, ],
  lower = qpred[1, ],
  upper = qpred[3, ]
)

obs_df <- data.frame(
  x = pX,
  y = pY
)

sst <- ggplot(df, aes(x = x, y = mean)) +
  geom_point(data = obs_df, aes(x = x, y = y), color = "darkgrey", size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.5) +
  geom_line(linewidth = 3.5) +
  labs(
    x = NULL,
    y = NULL) +
  theme_bw() +
  theme(axis.title = element_text(size = 12, face = "plain", hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank())

ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/plots/t.mac.f/sst.tiff", plot = sst, width = 8, height = 8, units = "cm", dpi = 600)


chl <- ggplot(df, aes(x = x, y = mean)) +
  geom_point(data = obs_df, aes(x = x, y = y), color = "darkgrey", size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.5) +
  geom_line(linewidth = 3.5) +
  labs(
    x = NULL,
    y = NULL) +
  theme_bw() +
  theme(axis.title = element_text(size = 12, face = "plain", hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank())

ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/plots/t.mac.f/chl.tiff", plot = chl, width = 8, height = 8, units = "cm", dpi = 600)


curr <- ggplot(df, aes(x = x, y = mean)) +
  geom_point(data = obs_df, aes(x = x, y = y), color = "darkgrey", size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.5) +
  geom_line(linewidth = 3.5) +
  labs(
    x = NULL,
    y = NULL) +
  theme_bw() +
  theme(axis.title = element_text(size = 12, face = "plain", hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank())

ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/plots/t.mac.f/curr.tiff", plot = curr, width = 8, height = 8, units = "cm", dpi = 600)

talkos <- ggplot(df, aes(x = x, y = mean)) +
  geom_point(data = obs_df, aes(x = x, y = y), color = "darkgrey", size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.5) +
  geom_line(size = 3.5) +
  labs(
    x = NULL,
    y = NULL) +
  theme_bw() +
  theme(axis.title = element_text(size = 12, face = "plain", hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank())

ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/plots/t.mac.f/talkos.tiff", plot = talkos, width = 8, height = 8, units = "cm", dpi = 600)

dsp <- ggplot(df, aes(x = x, y = mean)) +
  geom_point(data = obs_df, aes(x = x, y = y), color = "darkgrey", size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.5) +
  geom_line(size = 3.5) +
  labs(
    x = NULL,
    y = NULL) +
  theme_bw() +
  theme(axis.title = element_text(size = 12, face = "plain", hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank())

ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/plots/t.mac.f/dsp.tiff", plot = dsp, width = 8, height = 8, units = "cm", dpi = 600)

dv <- ggplot(df, aes(x = x, y = mean)) +
  geom_point(df, mapping = aes(x = x, y = mean), fill = "black", size = 3.5) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.25, linewidth = 2) +
  scale_x_discrete(labels = c("D", "N")) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.title = element_text(size = 12, face = "plain", hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 15, face = "bold"),
        axis.text.y = element_blank())

ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/plots/t.mac.f/dv.tiff", plot = dv, width = 8, height = 8, units = "cm", dpi = 600)

dst <- ggplot(df, aes(x = x, y = mean)) +
  geom_point(data = obs_df, aes(x = x, y = y), color = "darkgrey", size = 2) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "blue", alpha = 0.5) +
  geom_line(size = 3.5) +
  labs(
    x = NULL,
    y = NULL) +
  theme_bw() +
  theme(axis.title = element_text(size = 12, face = "plain", hjust = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_blank())
ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/plots/t.mac.c/dst.tiff", plot = dst, width = 8, height = 8, units = "cm", dpi = 600)


library(patchwork)
combined_plot <- (sst | chl) / (curr | talkos | dsp) 
combined_plot <- (sst | chl | dst)
combined_plot <- (sst)
combined_plot <- (chl | curr) / (talkos | dsp) 
combined_plot <- combined_plot + 
  plot_annotation(title = "Thysanoessa macrura (furcilia stage)",
                  theme = theme(plot.title = element_text(face = "bold", size = 20, hjust = 0.5)))

ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/partial_plot/t.gre.f.tiff", plot = combined_plot, width = 14, height = 12, units = "cm", dpi = 600)

##ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/partial_plot/t.mac.f.tiff", plot = combined_plot, width = 25, height = 17, units = "cm", dpi = 600)
##ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/partial_plot/e.val.f.tiff", plot = combined_plot, width = 24, height = 8, units = "cm", dpi = 600)
##ggsave("~/sst_chl_curr_talkos_dn_dsp_dst/partial_plot/e.val.c.tiff", plot = combined_plot, width = 8, height = 8, units = "cm", dpi = 600)

# Figure 4a: Spatial Prediction Plots: Historical
## load krill data
load("data_pp_hmsc.RData")

## load earth layers 
world_sf <- ne_countries(scale = "medium", returnclass = "sf")
world_sp <- as(world_sf, "Spatial")
extent_crop <- extent(55, 165, -70, -40)
world_crop <- crop(world_sp, extent_crop)

world_sf <- st_as_sf(world_crop)
bbox <- st_bbox(world_sf)

## loading the files
full.dir <- paste0("~/sst_chl_curr_talkos_dn_dsp_dst/full_ras")
full.files.raw <- list.files(full.dir)
full.files.pa <- file.path(full.dir, full.files.raw)

initial.dir <- paste0("~/sst_chl_curr_talkos_dn_dsp_dst/initial_ras")
initial.files.raw <- list.files(initial.dir)
initial.files.pa <- file.path(initial.dir, initial.files.raw)

final.dir <- paste0("~/sst_chl_curr_talkos_dn_dsp_dst/final_ras")
final.files.raw <- list.files(final.dir)
final.files.pa <- file.path(final.dir, final.files.raw)

## species names
species_names <- c(
  "Euphausia frigida (Adult Stage)", "Euphausia frigida (Calyptopis Stage)", "Euphausia frigida (Furcilia Stage)",
  "Euphausia longirostris", "Euphausia spinifera",
  "Euphausia superba (Adult Stage)",
  "Euphausia triacantha (Adult Stage)", "Euphausia triacantha (Furcilia Stage)",
  "Euphausia vallentini (Adult Stage)", "Euphausia vallentini (Calyptopis Stage)", "Euphausia vallentini (Furcilia Stage)",
  "Thysanoessa gregaria (Adult Stage)", "Thysanoessa gregaria (Furcilia Stage)",
  "Thysanoessa macrura (Adult Stage)", "Thysanoessa macrura (Calyptopis Stage)", "Thysanoessa macrura (Furcilia Stage)"
)

## palette for avg distribution
pal <- rev(paletteer_c("grDevices::Spectral", 1000))
nlev = 1000
my.at <- seq(from = 0.0,
             to = 1.0,length.out = nlev)

## southern ocean fronts
library("orsifronts")
data("orsifronts")

labels <- c("saf", "pf", "saccf", "sbdy")
orsi_sub <- orsifronts[orsifronts@data$front %in% labels, ]

ltys <- c(1, 2, 3, 4) 

plot_historical_layers <- function(file, file_initial, file_final, species_name, pal, 
                                   points_df, orsifronts, zlim = c(0, 1), out_dir = "spatial_maps"){
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  if (inherits(orsifronts, "sf")) {
    orsifronts_sp <- as(orsifronts, "Spatial")
  } else {
    orsifronts_sp <- orsifronts
  }
  
  ## Define a vector of line types
  ltys <- c(1, 2, 3, 4)  # solid, dashed, dotted, dotdash, longdash, twodash
  
  ## Unique front labels
  labels <- c("saf", "pf", "saccf", "sbdy")
  orsi_sub <- orsifronts[orsifronts@data$front %in% labels, ]
  ## Match colors (all black here) and ltys
  cols <- rep("black", length(labels))
  ltys <- ltys[seq_along(labels)]  # if fewer than 6 fronts, only take what's needed
  
  r <- rast(file)
  r <- clamp(r, lower=0, upper=1, values=TRUE)
  empty <- r[[1]]
  values(empty) <- NA
  names(empty) <- "presence_absence"
  new <- c(r, empty)
  r_stack <- stack(new) 
  
  layer_names <- c( "Predicted Distribution", "97.5% CI", "2.5% CI", "Species Occurrence")
  
  presence_points_df <- points_df[points_df[, terra::varnames(r)[1]] == 1, ]
  
  ## Load rasters
  r_init <- rast(file_initial)
  r_final <- rast(file_final)
  
  ## Difference
  r_diff <- r_final - r_init
  r_stack2 <- stack(r_diff)
  
  ## Define your limits
  neg_limit <- -0.4
  pos_limit <- 0.89
  nlev <- 1000
  
  ## Number of colors below and above zero, proportional to range
  n_neg <- round(nlev * abs(neg_limit) / (abs(neg_limit) + pos_limit))
  n_pos <- nlev - n_neg
  
  ## Create palettes separately for negative and positive sides
  pal_neg <- colorRampPalette(c("#8e0152", "#c51b7d", "#de77ae", "#f1b6da", "#fde0ef", "#f7f7f7"))(n_neg)
  pal_pos <- colorRampPalette(c("#f7f7f7", "#e6f5d0", "#b8e186", "#7fbc41", "#4d9221", "#276419"))(n_pos)
  
  ## Combine into one palette
  pal2 <- c(pal_neg, pal_pos)
  
  ## Breaks aligned so 0 is exactly at midpoint colour
  my.at2 <- seq(from = neg_limit, to = pos_limit, length.out = length(pal2))
  
  
  par_settings <- list(
    layout.heights = list(main.key.padding = 1),
    layout.widths = list(left.padding = 0.5, key.ylab.padding = 0.5, axis.key.padding = 0.5, right.padding = 0.5)
  )
  
  ## plot rasters
  
  p1 <- levelplot(r_stack[[4]], 
                  col.regions = "white",
                  main = list("\n Species Occurrence", fontface = "plain", x = 0.725, cex = 1),
                  colorkey = FALSE, margin = FALSE,
                  scales = list(
                    y = list(draw = TRUE, cex = 0.6, tck = 0.6),  # hides y-axis ticks and labels
                    x = list(draw = TRUE, cex = 0.6, tck = 0.6)    # keeps x-axis ticks and labels
                  ),
                  key = list(
                    space = "left",
                    lines = list(
                      col = c("transparent", cols),     # first "line" invisible
                      lty = c(1, ltys),
                      lwd = c(0, rep(1.5, length(labels)))
                    ),
                    text = list(
                      c("Fronts", "SAF", "PF", "SACCF", "SBDY"),
                      cex = c(1, rep(0.75, length(labels)))
                    ),
                    padding.text = 2,
                    between = 1
                  ), par.settings = par_settings) +
    latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
    latticeExtra::layer({
      sp.points(SpatialPoints(d[, c("lon", "lat")]),
                col = "grey90", cex = 0.5, pch = 16)
      sp.points(SpatialPoints(p[, c("lon", "lat")]),
                col = "red", cex = 0.5, pch = 16)
    }, data = list(d = points_df, p = presence_points_df))
  
  p2 <- levelplot(r_stack[[1]], 
                  col.regions = pal, 
                  at = seq(zlim[1], zlim[2], length.out = 100),
                  main = list(" Mean Predicted Distribution \n (2000 - 2014)", fontface = "plain", cex = 1, x = 0.45),
                  colorkey = list(labels = list(cex = 0.75), width = 1.0, axis.line = list(lwd = 0.4)), margin = FALSE,
                  scales = list(
                    y = list(draw = FALSE),  # hides y-axis ticks and labels
                    x = list(draw = TRUE, cex = 0.6, tck = 0.6)    # keeps x-axis ticks and labels
                  ),
                  ylab = NULL, par.settings = par_settings) +
    latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
    latticeExtra::layer({
      for (i in seq_along(orsi_sub@lines)) {
        lty_i <- ltys[(i - 1) %% length(ltys) + 1]
        for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
          coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
          panel.lines(coords[, 1], coords[, 2], col = "white", lwd = 1, lty = lty_i)
        }
      }
    })
  
  p3 <- levelplot(r_stack2[[1]],
                  margin = FALSE,
                  col.regions = pal2,
                  at = my.at2,
                  layer = 1,
                  main = list("Change over Study \n Period (2000 - 2014)", fontface = "plain", cex = 1, x = 0.45),
                  colorkey = list(labels = list(cex = 0.75), width = 1.0, axis.line = list(lwd = 0.4)),
                  scales = list(
                    y = list(draw = FALSE),  # hides y-axis ticks and labels
                    x = list(draw = TRUE, cex = 0.6, tck = 0.6)    # keeps x-axis ticks and labels
                  ), xlab = list(label = "Longitude",cex = 1), 
                  ylab = NULL, par.settings = par_settings) +
    latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
    latticeExtra::layer({
      for (i in seq_along(orsi_sub@lines)) {
        lty_i <- ltys[(i - 1) %% length(ltys) + 1]
        for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
          coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
          panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
        }
      }
    })
  
  combined_plots <- arrangeGrob(p1, p2, p3, ncol = 3, widths = c(1.5, 1.0, 1.0), top = NULL)
  
  fname <- tools::file_path_sans_ext(basename(file))
  fname <- gsub("[^A-Za-z0-9_\\-]", "_", fname)
  
  outfile <- file.path(out_dir, paste0(fname, ".tiff"))
  
  tiff(outfile, width = 24, height = 8, units = "cm", res = 600)
  
  ## Draw with title on top
  layout <- grid.layout(
    nrow = 2,
    ncol = 1,
    heights = unit.c(unit(2, "cm"), unit(1, "null")) # 2 cm gap for title row
  )
  
  grid.newpage()
  pushViewport(viewport(layout = layout))
  pushViewport(viewport(layout.pos.row = 1))
  grid.text(species_name, y = unit(0.5, "npc"), gp = gpar(fontsize = 20, fontface = "bold"))
  popViewport()
  pushViewport(viewport(layout.pos.row = 2))
  grid.draw(combined_plots)
  popViewport()
  
  dev.off()
  
  message("Saved: ", outfile) 
}

for (i in seq_along(full.files.pa)) {
  plot_historical_layers(
    file = full.files.pa[i],
    file_initial = initial.files.pa[i],
    file_final = final.files.pa[i],
    species_name = species_names[i],
    pal = pal,
    zlim = c(0,1),
    out_dir = "historical_maps",
    orsifronts = orsifronts,
    points_df = krill
  )
}

# Figure 4b: uncertainty plots only: credible intervals
plot_species_layers2 <- function(file, species_name, pal, points_df, orsifronts, zlim = c(0, 1), out_dir = "spatial_maps_uncertainty") {
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  if (inherits(orsifronts, "sf")) {
    orsifronts_sp <- as(orsifronts, "Spatial")
  } else {
    orsifronts_sp <- orsifronts
  }
  
  # Define a vector of line types
  ltys <- c(1, 2, 3, 4)  # solid, dashed, dotted, dotdash, longdash, twodash
  
  # Unique front labels
  labels <- c("stf", "saf", "pf", "saccf")
  orsi_sub <- orsifronts[orsifronts@data$front %in% labels, ]
  # Match colors (all black here) and ltys
  cols <- rep("black", length(labels))
  ltys <- ltys[seq_along(labels)]  # if fewer than 6 fronts, only take what's needed
  
  r <- rast(file)
  r <- clamp(r, lower=0, upper=1, values=TRUE)
  empty <- r[[1]]
  values(empty) <- NA
  names(empty) <- "presence_absence"
  new <- c(r, empty)
  r_stack <- stack(new) 
  
  layer_names <- c( "Predicted Distribution", "97.5% CI", "2.5% CI", "Species Occurrence")
  
  presence_points_df <- points_df[points_df[, terra::varnames(r)[1]] == 1, ]
  
  par_settings <- list(
    layout.heights = list(main.key.padding = 1),
    layout.widths = list(left.padding = 0.5, key.ylab.padding = 0.5, axis.key.padding = 0.5, right.padding = 0.5)
  )
  
  p3 <- levelplot(r_stack[[3]],
                  col.regions = pal,
                  at = seq(zlim[1], zlim[2], length.out = 100),
                  main = list("2.5% Credible Interval", fontface = "plain", x = 0.725, cex = 1),
                  colorkey = NULL, margin = FALSE,
                  scales = list(
                    y = list(draw = TRUE, cex = 0.6, tck = 0.6),  # hides y-axis ticks and labels
                    x = list(draw = TRUE, cex = 0.6, tck = 0.6)    # keeps x-axis ticks and labels
                  ),
                  key = list(
                    space = "left",
                    lines = list(
                      col = c("transparent", cols),     # first "line" invisible
                      lty = c(1, ltys),
                      lwd = c(0, rep(1.5, length(labels)))
                    ),
                    text = list(
                      c("Fronts", "STF", "SAF", "PF", "SACCF"),
                      cex = c(1, rep(0.75, length(labels)))
                    ),
                    padding.text = 2,
                    between = 1
                  ), par.settings = par_settings) +
    latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
    latticeExtra::layer({
      for (i in seq_along(orsi_sub@lines)) {
        lty_i <- ltys[(i - 1) %% length(ltys) + 1]
        for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
          coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
          panel.lines(coords[, 1], coords[, 2], col = "white", lwd = 1, lty = lty_i)
        }
      }
    })
  
  p4 <- levelplot(r_stack[[2]],
                  col.regions = pal,
                  at = seq(zlim[1], zlim[2], length.out = 100),
                  main = list("97.5% Credible Interval", fontface = "plain", cex = 1, x = 0.45),
                  colorkey = list(labels = list(cex = 0.8)), margin = FALSE,
                  scales = list(
                    y = list(draw = FALSE),  # hides y-axis ticks and labels
                    x = list(draw = TRUE, cex = 0.6, tck = 0.6)    # keeps x-axis ticks and labels
                  ),
                  ylab = NULL, par.settings = par_settings) +
    latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
    latticeExtra::layer({
      for (i in seq_along(orsi_sub@lines)) {
        lty_i <- ltys[(i - 1) %% length(ltys) + 1]
        for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
          coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
          panel.lines(coords[, 1], coords[, 2], col = "white", lwd = 1, lty = lty_i)
        }
      }
    })
  
  combined_plots <- arrangeGrob(p3, p4, ncol = 2, widths = c(1.5, 1.2), top = NULL)
  
  fname <- tools::file_path_sans_ext(basename(file))
  fname <- gsub("[^A-Za-z0-9_\\-]", "_", fname)
  
  outfile <- file.path(out_dir, paste0(fname, ".tiff"))
  
  tiff(outfile, width = 20, height = 8, units = "cm", res = 600)
  
  # Draw with title on top
  layout <- grid.layout(
    nrow = 2,
    ncol = 1,
    heights = unit.c(unit(2, "cm"), unit(1, "null")) # 2 cm gap for title row
  )
  
  grid.newpage()
  pushViewport(viewport(layout = layout))
  pushViewport(viewport(layout.pos.row = 1))
  grid.text(species_name, y = unit(0.5, "npc"), gp = gpar(fontsize = 20, fontface = "bold"))
  popViewport()
  pushViewport(viewport(layout.pos.row = 2))
  grid.draw(combined_plots)
  popViewport()
  
  dev.off()
  
  message("Saved: ", outfile)
}

for (i in seq_along(full.files.pa)) {
  plot_species_layers2(
    file = full.files.pa[i],
    species_name = species_names[i],
    pal = pal,
    # pal2 = pal2,
    zlim = c(0,1),
    out_dir = "spatial_maps_uncertainty",
    orsifronts = orsifronts,
    points_df = krill
  )
}

# Figure 5: Spatial Prediction Plots: Future
world_sf <- ne_countries(scale = "medium", returnclass = "sf")
world_sp <- as(world_sf, "Spatial")
extent_crop <- extent(55, 165, -70, -38)
world_crop <- crop(world_sp, extent_crop)

past.dir <- paste0("full_ras")
past.files.raw <- list.files(past.dir)
past.files.pa <- file.path(past.dir, past.files.raw)

degree2.dir <- paste0("ssp585_2degree_ras")
degree2.files.raw <- list.files(degree2.dir)
degree2.files.pa <- file.path(degree2.dir, degree2.files.raw)

degree4.dir <- paste0("ssp585_4degree_ras")
degree4.files.raw <- list.files(degree4.dir)
degree4.files.pa <- file.path(degree4.dir, degree4.files.raw)

species_names <- c(
  "Euphausia frigida (Adult Stage)", "Euphausia frigida (Calyptopis Stage)", "Euphausia frigida (Furcilia Stage)",
  "Euphausia longirostris", "Euphausia spinifera",
  "Euphausia superba (Adult Stage)",
  "Euphausia triacantha (Adult Stage)", "Euphausia triacantha (Furcilia Stage)",
  "Euphausia vallentini (Adult Stage)", "Euphausia vallentini (Calyptopis Stage)", "Euphausia vallentini (Furcilia Stage)",
  "Thysanoessa gregaria (Adult Stage)", "Thysanoessa gregaria (Furcilia Stage)",
  "Thysanoessa macrura (Adult Stage)", "Thysanoessa macrura (Calyptopis Stage)", "Thysanoessa macrura (Furcilia Stage)"
)

pal <- rev(paletteer_c("grDevices::Spectral", 1000))
nlev = 1000
my.at <- seq(from = 0.0,
             to = 1.0,length.out = nlev)

# southern ocean fronts
library("orsifronts")
data("orsifronts")

labels <- c("saf", "pf", "saccf", "sbdy")
orsi_sub <- orsifronts[orsifronts@data$front %in% labels, ]

ltys <- c(1, 2, 3, 4) 

plot_species_diff2 <- function(file1, file2, file3, orsifronts, species_name, zlim = c(0, 1), out_dir = "changeplot") {
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  if (inherits(orsifronts, "sf")) {
    orsifronts_sp <- as(orsifronts, "Spatial")
  } else {
    orsifronts_sp <- orsifronts
  }
  
  # Define a vector of line types
  ltys <- c(1, 2, 3, 4)  # solid, dashed, dotted, dotdash, longdash, twodash
  
  # Unique front labels
  labels <- c("saf", "pf", "saccf", "sbdy")
  orsi_sub <- orsifronts[orsifronts@data$front %in% labels, ]
  # Match colors (all black here) and ltys
  cols <- rep("black", length(labels))
  ltys <- ltys[seq_along(labels)]  # if fewer than 6 fronts, only take what's needed
  
  names_species <- species_names <- c(
    "Euphausia frigida (Adult Stage)", "Euphausia frigida (Calyptopis Stage)", "Euphausia frigida (Furcilia Stage)",
    "Euphausia longirostris", "Euphausia spinifera",
    "Euphausia superba (Adult Stage)",
    "Euphausia triacantha (Adult Stage)", "Euphausia triacantha (Furcilia Stage)",
    "Euphausia vallentini (Adult Stage)", "Euphausia vallentini (Calyptopis Stage)", "Euphausia vallentini (Furcilia Stage)",
    "Thysanoessa gregaria (Adult Stage)", "Thysanoessa gregaria (Furcilia Stage)",
    "Thysanoessa macrura (Adult Stage)", "Thysanoessa macrura (Calyptopis Stage)", "Thysanoessa macrura (Furcilia Stage)"
  )
  
  r1 <- rast(file1)
  r2 <- rast(file2)
  r3 <- rast(file3)
  
  r2diff <- r2 - r1
  r4diff <- r3 - r1
  
  diff <- c(r2diff[[1]], r4diff[[1]])
  names(diff) <- c("degree2",
                   "degree4")
  
  ## set up colour pallettes
  pal <- rev(paletteer_c("grDevices::Spectral", 1000))
  nlev = 1000
  my.at <- seq(from = 0.0,
               to = 1.0,length.out = nlev)
  

  # Define your limits
  neg_limit <- -0.4
  pos_limit <- 0.89
  nlev <- 1000
  
  # Number of colors below and above zero, proportional to range
  n_neg <- round(nlev * abs(neg_limit) / (abs(neg_limit) + pos_limit))
  n_pos <- nlev - n_neg
  
  # Create palettes separately for negative and positive sides
  pal_neg <- colorRampPalette(c("#8e0152", "#c51b7d", "#de77ae", "#f1b6da", "#fde0ef", "#f7f7f7"))(n_neg)
  pal_pos <- colorRampPalette(c("#f7f7f7", "#e6f5d0", "#b8e186", "#7fbc41", "#4d9221", "#276419"))(n_pos)
  
  # Combine into one palette
  pal2 <- c(pal_neg, pal_pos)
  
  # Breaks aligned so 0 is exactly at midpoint colour
  my.at2 <- seq(from = neg_limit, to = pos_limit, length.out = length(pal2))
  
  #KRZ polygon
  # MPAs=load_MPAs()
  # KRZ <- MPAs[MPAs$GAR_Short_Label == "KRZ", ]
  # KRZ_ll <- st_transform(KRZ, 4326)
  # KRZ_sp <- as(KRZ_ll, "Spatial")
  # plot(KRZ_sp)
  
  p1 <- levelplot(r1[[1]], 
            col.regions = pal, 
            at = seq(zlim[1], zlim[2], length.out = 100),
            main = list("Mean Predicted Distribution \n(2000 - 2014)", fontface = "plain", cex = 0.9, x = 0.67),
            colorkey = list(labels = list(cex = 0.75), width = 1.0, axis.line = list(lwd = 0.4)), margin = FALSE,
            scales = list(
              y = list(draw = TRUE, cex = 0.6, tck = 0.6),  # hides y-axis ticks and labels
              x = list(draw = TRUE, cex = 0.6, tck = 0.6)    # keeps x-axis ticks and labels
            ),
            key = list(
              space = "left",
              lines = list(
                col = c("transparent", cols),     # first "line" invisible
                lty = c(1, ltys),
                lwd = c(0, rep(1.5, length(labels)))
              ),
              text = list(
                c("Fronts", "SAF", "PF", "SACCF", "SBDY"),
                cex = c(1, rep(0.75, length(labels)))
              ),
              padding.text = 2,
              between = 1
            ),
            par.settings = list(
              strip.background = list(col = "transparent"),
              strip.border = list(col = "transparent"),
              layout.heights = list(strip = 2)
            )) +
    latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
    latticeExtra::layer({
      for (i in seq_along(orsi_sub@lines)) {
        lty_i <- ltys[(i - 1) %% length(ltys) + 1]
        for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
          coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
          panel.lines(coords[, 1], coords[, 2], col = "white", lwd = 1, lty = lty_i)
        }
      }
    })
  #+
   # latticeExtra::layer(sp.polygons(KRZ_sp, fill = NA, col = "red", lwd = 2, lty = 2))
  
  p2 <- levelplot(diff,
                 col.regions = pal2, 
                 layout = c(2, 1),
                 at = my.at2,
                 main = list(" \n ", fontface = "plain", cex = 0.9, x = 0.67),
                 names.attr = c("", ""),
                 colorkey = list(labels = list(cex = 0.75), width = 1.0, axis.line = list(lwd = 0.4)), margin = FALSE,
                 scales = list(
                   y = list(draw = FALSE),  # hides y-axis ticks and labels
                   x = list(draw = TRUE, cex = 0.6, tck = 0.6)    # keeps x-axis ticks and labels
                 ),  
                 ylab = NULL,
                 par.settings = list(
                   strip.background = list(col = "transparent"),
                   strip.border = list(col = "transparent"),
                   layout.heights = list(strip = 0),
                   par.strip.text = list(cex = 1)  # controls size
                 )) +
    latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
    latticeExtra::layer({
      for (i in seq_along(orsi_sub@lines)) {
        lty_i <- ltys[(i - 1) %% length(ltys) + 1]
        for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
          coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
          panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
        }
      }
    })+
    latticeExtra::layer({
      for (i in seq_along(orsi_sub@lines)) {
        lty_i <- ltys[(i - 1) %% length(ltys) + 1]
        for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
          coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
          panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
        }
      }
    })
  #+
   # latticeExtra::layer(sp.polygons(KRZ_sp, fill = NA, col = "black", lwd = 2, lty = 2))
  
  fname <- tools::file_path_sans_ext(basename(file1))
  fname <- gsub("[^A-Za-z0-9_\\-]", "_", fname)
  
  outfile <- file.path(out_dir, paste0(fname, ".tiff"))
  
  tiff(outfile,
       width = 24,
       height = 8,
       units = "cm",
       res = 600,
       compression = "lzw")
  
  grid.arrange(p1, p2, ncol = 2, widths = c(1,1.09))
  dev.off()
  
  message("Saved: ", outfile)
}

for (i in seq_along(past.files.pa)) {
  plot_species_diff2(
    file1 = past.files.pa[i],
    file2 = degree2.files.pa[i],
    file3 = degree4.files.pa[i],
    species_name = species_names[i],
    orsifronts = orsifronts,
    zlim = c(0, 1),
    out_dir = "future_changes")
}

# Figure 6: Beta Coefficient Plot

load("hmsc_model.RData")

fitSepTF$spNames <- c(
  "E. frigida (Adult)", "E. frigida (Calyptopis)", "E. frigida (Furcilia)",
  "E. longirostris", "E. spinifera",
  "E. superba (Adult)",
  "E. triacantha (Adult)", "E. triacantha (Furcilia)",
  "E. vallentini (Adult)", "E. vallentini (Calyptopis)", "E. vallentini (Furcilia)",
  "T. gregaria (Adult)", "T. gregaria (Furcilia)",
  "T. macrura (Adult)", "T. macrura (Calyptopis)", "T. macrura (Furcilia)"
)

fitSepTF$covNames <- c(
  "Intercept",
  "Sea Surface Temperature",
  "Surface Chlorophyll-a Concentration",
  "Surface Current Intensity: 1",
  "Surface Current Intensity: 2",
  "Total Surface Alkalinity",
  "Diel Vertical Migration: Night",
  "No. of Days since Spring: 1",
  "No. of Days since Spring: 2",
  "No. of Days since Start of Study"
)

hM = fitSepTF
postBeta = getPostEstimate(fitSepTF, parName="Beta")
colorLevels=200
post=postBeta
param="Support"
supportLevel = 0.95
plotTree = FALSE
spNames = hM$spNames
covNames = hM$covNames

mbeta=post$mean
betaP=post$support

if(param=="Support"){
  toPlot = 2*betaP-1
  toPlot = toPlot * ((betaP>supportLevel) + (betaP<(1-supportLevel))>0)
  betaMat = matrix(toPlot, nrow=hM$nc, ncol=ncol(hM$Y))
}

rownames(betaMat) = covNames
colnames(betaMat) = spNames

df_beta <- as.data.frame(betaMat)

df_beta$Covariate <- rownames(betaMat)

df_beta_long <- melt(df_beta, id.vars = "Covariate",
                     variable.name = "Species",
                     value.name = "Beta")

df_beta_long$Covariate <- factor(df_beta_long$Covariate,
                                 levels =c(
                                   "Intercept",
                                   "Sea Surface Temperature",
                                   "Surface Chlorophyll-a Concentration",
                                   "Surface Current Intensity: 1",
                                   "Surface Current Intensity: 2",
                                   "Total Surface Alkalinity",
                                   "Diel Vertical Migration: Night",
                                   "No. of Days since Spring: 1",
                                   "No. of Days since Spring: 2",
                                   "No. of Days since Start of Study"
                                 ))

df_beta_long$Species <- factor(df_beta_long$Species,
                               levels = rev(c("E. frigida (Calyptopis)", "E. frigida (Furcilia)", "E. frigida (Adult)", 
                                              "E. longirostris", "E. spinifera", 
                                              "E. superba (Adult)", 
                                              "E. triacantha (Furcilia)","E. triacantha (Adult)", 
                                              "E. vallentini (Calyptopis)", "E. vallentini (Furcilia)","E. vallentini (Adult)", 
                                              "T. gregaria (Furcilia)","T. gregaria (Adult)", 
                                              "T. macrura (Calyptopis)", "T. macrura (Furcilia)", "T. macrura (Adult)")))

tiff("Figure 5.tiff", width = 18, height = 12, units = "cm", res = 600)

ggplot(df_beta_long, aes(x = Covariate, y = Species, fill = Beta)) +
  geom_tile(color = "grey70") +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = 0, limits = c(-1, 1)
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank()
  ) +
  labs(fill = "Effect size", x = NULL, y = NULL)

dev.off()

# Figure 7: environmental variables spatial plot
world_sf <- ne_countries(scale = "medium", returnclass = "sf")
world_sp <- as(world_sf, "Spatial")
extent_crop <- extent(60, 160, -70, -42)
world_crop <- crop(world_sp, extent_crop)

full <- readRDS("full_stack.rds")
ssp585_40<- readRDS("ssp585_40.rds")
ssp585_80<- readRDS("ssp585_80.rds")

# southern ocean fronts
library("orsifronts")
data("orsifronts")

labels <- c("saf", "pf", "saccf", "sbdy")
orsi_sub <- orsifronts[orsifronts@data$front %in% labels, ]

ltys <- c(1, 2, 3, 4) 

cols <- rep("black", length(labels))

# Extract only SST
r_sst <- c(full$sst, ssp585_40$sst, ssp585_80$sst)
names(r_sst) <- c("sst1", "sst2", "sst3")

diff2 <- r_sst$sst2 - r_sst$sst1
diff4 <- r_sst$sst3 - r_sst$sst1

pal <- rev(paletteer_c("grDevices::Spectral", 1000))
nlev = 1000
my.at <- seq(from = -2,
             to = 20,length.out = nlev)

# Define your limits
neg_limit <- -1
pos_limit <- 4
nlev <- 1000

# Number of colors below and above zero, proportional to range
n_neg <- round(nlev * abs(neg_limit) / (abs(neg_limit) + pos_limit))
n_pos <- nlev - n_neg

# Create palettes separately for negative and positive sides
pal_neg <- colorRampPalette(c("#8e0152", "#c51b7d", "#de77ae", "#f1b6da", "#fde0ef", "#f7f7f7"))(n_neg)
pal_pos <- colorRampPalette(c("#f7f7f7", "#e6f5d0", "#b8e186", "#7fbc41", "#4d9221", "#276419"))(n_pos)

# Combine into one palette
pal2 <- c(pal_neg, pal_pos)

# Breaks aligned so 0 is exactly at midpoint colour
my.at2 <- seq(from = neg_limit, to = pos_limit, length.out = length(pal2))

p1 <- levelplot(r_sst$sst1,
                 col.regions = pal,
                 at = my.at,
                 margin = FALSE,
                 main = list(label = "Mean (2000 - 2014)", font = 1, cex = 1, x = 0.65),
                 scales = list(x = list(draw = FALSE),  
                               y = list(draw = TRUE)),
                key = list(
                  space = "left",
                  lines = list(
                    col = c("transparent", cols),     # first "line" invisible
                    lty = c(1, ltys),
                    lwd = c(0, rep(1.5, length(labels)))
                  ),
                  text = list(
                    c("Fronts", "SAF", "PF", "SACCF", "SBDY"),
                    cex = c(1, rep(0.75, length(labels)))
                  ),
                  padding.text = 2,
                  between = 1
                ),
                xlab = NULL,
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 2)
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })


p2 <- levelplot(c(diff2, diff4),
                col.regions = pal2,
                at = my.at2,
                layout = c(2,1),
                scales = list(x = list(draw = FALSE),  
                              y = list(draw = FALSE)),
                xlab = NULL,
                ylab = NULL,
                margin = FALSE,
                names.attr = c("", ""),  # empty names for 2 panels
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 0),
                  par.strip.text = list(cex = 1)  # controls size
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })


tiff("sst.tiff",
     width = 30,
     height = 6,
     units = "cm",
     res = 600,
     compression = "lzw")

grid.arrange(p1, p2, ncol = 2, widths = c(0.85,1))
dev.off()

# Extract only chl
r_chl <- c(full$chl, ssp585_40$chl, ssp585_80$chl)
names(r_chl) <- c("chl1", "chl2", "chl3")

pal <- rev(paletteer_c("grDevices::Spectral", 1000))
nlev = 1000
my.at <- seq(from = 1.513535e-08,
             to = 5.424882e-07,length.out = nlev)

diff2 <- r_chl$chl2 - r_chl$chl1
diff4 <- r_chl$chl3 - r_chl$chl1

# Define your limits
neg_limit <- -7.988926e-08
pos_limit <- 7.284440e-08
nlev <- 1000

# Number of colors below and above zero, proportional to range
n_neg <- round(nlev * abs(neg_limit) / (abs(neg_limit) + pos_limit))
n_pos <- nlev - n_neg

# Create palettes separately for negative and positive sides
pal_neg <- colorRampPalette(c("#8e0152", "#c51b7d", "#de77ae", "#f1b6da", "#fde0ef", "#f7f7f7"))(n_neg)
pal_pos <- colorRampPalette(c("#f7f7f7", "#e6f5d0", "#b8e186", "#7fbc41", "#4d9221", "#276419"))(n_pos)

# Combine into one palette
pal2 <- c(pal_neg, pal_pos)

# Breaks aligned so 0 is exactly at midpoint colour
my.at2 <- seq(from = neg_limit, to = pos_limit, length.out = length(pal2))

p1 <- levelplot(r_chl$chl1,
                col.regions = pal,
                at = my.at,
                margin = FALSE,
                main = list(label = "Mean (2000 - 2014)", font = 1, cex = 1, x = 0.65),
                scales = list(x = list(draw = FALSE),  
                              y = list(draw = TRUE)),
                key = list(
                  space = "left",
                  lines = list(
                    col = c("transparent", cols),     # first "line" invisible
                    lty = c(1, ltys),
                    lwd = c(0, rep(1.5, length(labels)))
                  ),
                  text = list(
                    c("Fronts", "SAF", "PF", "SACCF", "SBDY"),
                    cex = c(1, rep(0.75, length(labels)))
                  ),
                  padding.text = 2,
                  between = 1
                ),
                xlab = NULL,
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 2)
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })

p2 <- levelplot(c(diff2, diff4),
                col.regions = pal2,
                at = my.at2,
                layout = c(2,1),
                scales = list(x = list(draw = FALSE),  
                              y = list(draw = FALSE)),
                xlab = NULL,
                ylab = NULL,
                margin = FALSE,
                names.attr = c("", ""),  # empty names for 2 panels
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 0),
                  par.strip.text = list(cex = 1)  # controls size
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })


tiff("chl.tiff",
     width = 30,
     height = 6,
     units = "cm",
     res = 600,
     compression = "lzw")

grid.arrange(p1, p2, ncol = 2, widths = c(0.85,1))
dev.off()

# Extract only curr
r_curr <- c(full$curr, ssp585_40$curr, ssp585_80$curr)
names(r_curr) <- c("curr1", "curr2", "curr3")

pal <- rev(paletteer_c("grDevices::Spectral", 1000))
nlev = 1000
my.at <- seq(from = 0.006507826,
             to = 0.377678365 ,length.out = nlev)

diff2 <- r_curr$curr2 - r_curr$curr1
diff4 <- r_curr$curr3 - r_curr$curr1

# Define your limits
neg_limit <- -0.05594383
pos_limit <- 0.05781026 
nlev <- 1000

# Number of colors below and above zero, proportional to range
n_neg <- round(nlev * abs(neg_limit) / (abs(neg_limit) + pos_limit))
n_pos <- nlev - n_neg

# Create palettes separately for negative and positive sides
pal_neg <- colorRampPalette(c("#8e0152", "#c51b7d", "#de77ae", "#f1b6da", "#fde0ef", "#f7f7f7"))(n_neg)
pal_pos <- colorRampPalette(c("#f7f7f7", "#e6f5d0", "#b8e186", "#7fbc41", "#4d9221", "#276419"))(n_pos)

# Combine into one palette
pal2 <- c(pal_neg, pal_pos)

# Breaks aligned so 0 is exactly at midpoint colour
my.at2 <- seq(from = neg_limit, to = pos_limit, length.out = length(pal2))

p1 <- levelplot(r_curr$curr1,
                col.regions = pal,
                at = my.at,
                margin = FALSE,
                main = list(label = "Mean (2000 - 2014)", font = 1, cex = 1, x = 0.65),
                scales = list(x = list(draw = FALSE),  
                              y = list(draw = TRUE)),
                key = list(
                  space = "left",
                  lines = list(
                    col = c("transparent", cols),     # first "line" invisible
                    lty = c(1, ltys),
                    lwd = c(0, rep(1.5, length(labels)))
                  ),
                  text = list(
                    c("Fronts", "SAF", "PF", "SACCF", "SBDY"),
                    cex = c(1, rep(0.75, length(labels)))
                  ),
                  padding.text = 2,
                  between = 1
                ),
                xlab = NULL,
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 2)
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })


p2 <- levelplot(c(diff2, diff4),
                col.regions = pal2,
                at = my.at2,
                layout = c(2,1),
                scales = list(x = list(draw = FALSE),  
                              y = list(draw = FALSE)),
                xlab = NULL,
                ylab = NULL,
                margin = FALSE,
                names.attr = c("", ""),  # empty names for 2 panels
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 0),
                  par.strip.text = list(cex = 1)  # controls size
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })


tiff("curr.tiff",
     width = 30,
     height = 6,
     units = "cm",
     res = 600,
     compression = "lzw")

grid.arrange(p1, p2, ncol = 2, widths = c(0.85,1))
dev.off()

# Extract only talkos
r_talkos <- c(full$talkos, ssp585_40$talkos, ssp585_80$talkos)
names(r_talkos) <- c("r_talkos1", "r_talkos2", "r_talkos3")

pal <- rev(paletteer_c("grDevices::Spectral", 1000))
nlev = 1000
my.at <- seq(from = 2.240504 ,
             to = 2.353399 ,length.out = nlev)

diff2 <- r_talkos$r_talkos2 - r_talkos$r_talkos1
diff4 <- r_talkos$r_talkos3 - r_talkos$r_talkos1

# Define your limits
neg_limit <- -0.04025946  
pos_limit <- 0.04 #0.01208703
nlev <- 1000

# Number of colors below and above zero, proportional to range
n_neg <- round(nlev * abs(neg_limit) / (abs(neg_limit) + pos_limit))
n_pos <- nlev - n_neg

# Create palettes separately for negative and positive sides
pal_neg <- colorRampPalette(c("#8e0152", "#c51b7d", "#de77ae", "#f1b6da", "#fde0ef", "#f7f7f7"))(n_neg)
pal_pos <- colorRampPalette(c("#f7f7f7", "#e6f5d0", "#b8e186", "#7fbc41", "#4d9221", "#276419"))(n_pos)

# Combine into one palette
pal2 <- c(pal_neg, pal_pos)

# Breaks aligned so 0 is exactly at midpoint colour
my.at2 <- seq(from = neg_limit, to = pos_limit, length.out = length(pal2))

p1 <- levelplot(r_talkos$r_talkos1,
                col.regions = pal,
                at = my.at,
                margin = FALSE,
                main = list(label = "Mean (2000 - 2014)", font = 1, cex = 1, x = 0.65),
                scales = list(x = list(draw = TRUE),  
                              y = list(draw = TRUE)),
                key = list(
                  space = "left",
                  lines = list(
                    col = c("transparent", cols),     # first "line" invisible
                    lty = c(1, ltys),
                    lwd = c(0, rep(1.5, length(labels)))
                  ),
                  text = list(
                    c("Fronts", "SAF", "PF", "SACCF", "SBDY"),
                    cex = c(1, rep(0.75, length(labels)))
                  ),
                  padding.text = 2,
                  between = 1
                ),
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 2)
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })

p2 <- levelplot(c(diff2, diff4),
                col.regions = pal2,
                at = my.at2,
                layout = c(2,1),
                scales = list(x = list(draw = TRUE),  
                              y = list(draw = FALSE)),
                ylab = NULL,
                margin = FALSE,
                names.attr = c("", ""),  # empty names for 2 panels
                par.settings = list(
                  strip.background = list(col = "transparent"),
                  strip.border = list(col = "transparent"),
                  layout.heights = list(strip = 0),
                  par.strip.text = list(cex = 1)  # controls size
                )) +
  latticeExtra::layer(sp.polygons(world_crop, fill = "gray90", col = "black")) +
  latticeExtra::layer({
    for (i in seq_along(orsi_sub@lines)) {
      lty_i <- ltys[(i - 1) %% length(ltys) + 1]
      for (j in seq_along(orsi_sub@lines[[i]]@Lines)) {
        coords <- orsi_sub@lines[[i]]@Lines[[j]]@coords
        panel.lines(coords[, 1], coords[, 2], col = "black", lwd = 1, lty = lty_i)
      }
    }
  })

tiff("talkos.tiff",
     width = 30,
     height = 6,
     units = "cm",
     res = 600,
     compression = "lzw")

grid.arrange(p1, p2, ncol = 2, widths = c(0.85,1))
dev.off()
















