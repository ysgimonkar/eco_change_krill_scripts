#load libraries
library(ncdf4)
library(raster)
library(tidyverse)
library(jsonify)
library(Hmsc)
library(terra)
library(plotrix)

#load stacks and model fit
ssp585_80 <- readRDS("ssp585_80.rds")
load("hmsc_model.RData")

##### Full period ######

#create empty raster
r2 <- ssp585_80$dn
empty.ra <- r2
empty.ra[] <- NA

# Identify which cells we have ignored before
sel.not.na <- which(!is.na(r2[]))

# Relevant env data
grid <- ssp585_80[]

# Spatial information
xy.grid.raw <- crds(r2)

# Remove NAs
sel <- which(complete.cases(grid))
XData.grid <- grid[sel,]
xy.grid <- data.frame(xy.grid.raw[sel,])

# Size of prediction boxes
xmin <- seq(ext(ssp585_80)[1]-0.25, ext(ssp585_80)[2]-0.25, by = 0.25) 
xmax <- seq(ext(ssp585_80)[1], ext(ssp585_80)[2], by = 0.25)
ymin <- seq(ext(ssp585_80)[3]-0.25, ext(ssp585_80)[4]-0.25, by = 0.25) 
ymax <- seq(ext(ssp585_80)[3], ext(ssp585_80)[4], by = 0.25)

#create a matrix of cells with and without data
cells_with_data <- matrix(NA, nrow=length(ymin), ncol=length(xmin))
for(i in 1:length(xmin)){
  print(i)
  for(k in 1:length(ymin)){
    sel.loop <- which(xy.grid[,1]>xmin[i] & xy.grid[,1]<xmax[i] &
                        xy.grid[,2]>ymin[k] & xy.grid[,2]<ymax[k])
    print(sel.loop)
    if(length(sel.loop>0)){
      cells_with_data[k,i] <- 1
    }
  }}

## parallel processing: PER CELL that contains values
library(doParallel)
library(foreach)
parallel::detectCores()
UseCores = parallel::detectCores() - 4
c1<-makeCluster(UseCores, outfile="", type="FORK") ## "FORK" is faster than "PSOCK", but only works on linux/mac
registerDoParallel(c1)
getDoParWorkers()

cell.sel.v <- which(!is.na(cells_with_data))
cell.sel.df <- which(!is.na(cells_with_data), arr.ind = TRUE)

ptm = proc.time()
foreach(j=1:length(cell.sel.v)) %dopar%{ 
  i <- cell.sel.df[j,2]
  k <- cell.sel.df[j,1]
  sel.loop <- which(xy.grid[,1]>xmin[i] & xy.grid[,1]<xmax[i] &
                      xy.grid[,2]>ymin[k] & xy.grid[,2]<ymax[k])
  print(i)
  
  if(length(sel.loop) == 1){
    XData.grid.loop <- as.data.frame(t(XData.grid[sel.loop,]))
  } else {
    XData.grid.loop <- as.data.frame(XData.grid[sel.loop,])
  }
  
  XData.grid.loop$dn <- as.factor("night")
  xy.grid.loop <- xy.grid[sel.loop,]
  
  ## setup prediction - pa
  Gradient.pa = prepareGradient(fitSepTF, XDataNew = XData.grid.loop, sDataNew = list(sample = xy.grid.loop))
  Gradient.pa$studyDesignNew <- data.frame(sample = as.factor(1:length(xy.grid.loop$x)))
  
  sdes <- data.frame(sample = as.factor(1:length(xy.grid.loop$x)))
  predY.loop.pa <- Hmsc:::predict.Hmsc(fitSepTF, XData = Gradient.pa$XDataNew, studyDesign = sdes, ranLevels =  Gradient.pa$rLNew,
                                       expected = TRUE, predictEtaMean = TRUE)
  
  rm(Gradient.pa)
  predY.loop.pa.array = simplify2array(predY.loop.pa)
  
  # Get posterior mean and std.error
  predY.pa.mean = as.data.frame(apply(predY.loop.pa.array, 1:2, mean))
  predY.pa.up = as.data.frame(apply(predY.loop.pa.array, 1:2, quantile,0.975))
  predY.pa.low = as.data.frame(apply(predY.loop.pa.array, 1:2, quantile,0.025))
  
  ## save-string for 0.25 deg cell tiles
  run.name <- sprintf("%06d",cell.sel.v[j])
  
  save(
    predY.pa.mean,predY.pa.up, predY.pa.low,
    sel.loop, XData.grid.loop, xy.grid.loop,
    file=paste0("~/hmsc-hpc-main/examples/Chapter 3/pred/",run.name,".Rdata"))
  rm(predY.loop.pa, predY.pa.mean, predY.pa.up, predY.pa.low)
}
computational.time = proc.time() - ptm
parallel::stopCluster(cl = c1)

#assign species names
sp.v <- fitSepTF$spNames

## identify prediction files that we need to load
pred.dir <- paste0("~/hmsc-hpc-main/examples/Chapter 3/pred/")
pred.files.raw <- list.files(pred.dir)
pred.files.pa <- pred.files.raw

#load the first file
load(paste0(pred.dir,pred.files.pa[1]))

## which cells do we need to fill with data
row.numbers <- as.numeric(rownames(xy.grid[sel.loop,]))
all.sel.ra <- sel.not.na[sel[row.numbers]]

## fill objects for each value
all.predY.mean <- predY.pa.mean
all.predY.up <- predY.pa.up
all.predY.low <- predY.pa.low

#loop for other saved objects
for(i in 2:length(pred.files.pa)){
  print(i)
  load(paste0(pred.dir,pred.files.pa[i]))
  row.numbers <- as.numeric(rownames(xy.grid[sel.loop,]))
  all.sel.ra <- c(all.sel.ra, sel.not.na[sel[row.numbers]])
  all.predY.mean <- rbind(all.predY.mean, predY.pa.mean)
  all.predY.up <- rbind(all.predY.up, predY.pa.up)
  all.predY.low <- rbind(all.predY.low, predY.pa.low)
}

#fill raster cells with values from the prediction file, save mean and ci output for each species
colnames(all.predY.mean) <- gsub("[/()]", "", colnames(all.predY.mean))
pred.ra <- c(empty.ra, empty.ra, empty.ra)

pred.ra[[1]][all.sel.ra]  <- all.predY.mean[,1]
pred.ra[[2]][all.sel.ra] <- all.predY.up[,1]
pred.ra[[3]][all.sel.ra] <- all.predY.low[,1]
sp.nam <- colnames(all.predY.mean)[1]
names(pred.ra) <- c(paste0(sp.nam,"_mean"), paste0(sp.nam,"_up"), paste0(sp.nam,"_low"))
writeRaster(pred.ra, file=paste0("~/hmsc-hpc-main/examples/Chapter 3/ssp585_80_ras/",sp.nam,".tif"), overwrite=TRUE)
for(j in 1:ncol(all.predY.mean)){
  print(j)
  pred.ra <- c(empty.ra, empty.ra, empty.ra)
  pred.ra[[1]][all.sel.ra]  <- all.predY.mean[,j]
  pred.ra[[2]][all.sel.ra]  <- all.predY.up[,j]
  pred.ra[[3]][all.sel.ra]  <- all.predY.low[,j]
  print("calculations done, saving now")
  sp.nam <- colnames(all.predY.mean)[j]
  names(pred.ra) <- c(paste0(sp.nam,"_mean"), paste0(sp.nam,"_up"), paste0(sp.nam,"_low"))
  writeRaster(pred.ra, file=paste0("~/hmsc-hpc-main/examples/Chapter 3/ssp585_80_ras/",sp.nam,".tif"), overwrite=TRUE)
}

###########
