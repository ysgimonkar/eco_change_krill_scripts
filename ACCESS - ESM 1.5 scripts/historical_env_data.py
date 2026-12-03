import warnings
warnings.filterwarnings("ignore") # Suppress warnings for these docs
import intake
import xarray as xr
from xmip.preprocessing import rename_cmip6, promote_empty_dims, broadcast_lonlat, replace_x_y_nominal_lat_lon, correct_lon, correct_coordinates, parse_lon_lat_bounds, maybe_convert_bounds_to_vertex, maybe_convert_vertex_to_bounds
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

#create catalog
catalog = intake.cat.access_nri

#source catalog data
esm_datastore = catalog.search(name="cmip6_fs38").to_source()

#filter variables from catalog
sst0_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", variable_id = "tos", frequency = "day", file_type = "f", time_range = ["20000101-20091231"])
sst1_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", variable_id = "tos", frequency = "day", file_type = "f", time_range = ["20100101-2014*"])
chl0_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "chl", frequency = "mon", time_range = ["200001-200912"])
chl1_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "chl", frequency = "mon", time_range = ["201001-2014*"])
chlx_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "chl", frequency = "mon", time_range = ['199001-199912'])
u0_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "uo", frequency = "mon", time_range = ["200001-200912"])
u1_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "uo", frequency = "mon", time_range = ["201001-2014*"])
ux_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "uo", frequency = "mon", time_range = ['199001-199912'])
v0_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "vo", frequency = "mon", time_range = ["200001-200912"])
v1_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "vo", frequency = "mon", time_range = ["201001-2014*"])
vx_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "vo", frequency = "mon", time_range = ['199001-199912'])
talkos_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "historical", file_type = "f", variable_id = "talkos", frequency = "mon", time_range = ["185001-201412"])

#sst0_filtered.df.head()

#load the dataset
sst0_dict = sst0_filtered.to_dataset_dict()
sst1_dict = sst1_filtered.to_dataset_dict()
chl0_dict = chl0_filtered.to_dataset_dict()
chl1_dict = chl1_filtered.to_dataset_dict()
chlx_dict = chlx_filtered.to_dataset_dict()
u0_dict = u0_filtered.to_dataset_dict()
u1_dict = u1_filtered.to_dataset_dict()
ux_dict = ux_filtered.to_dataset_dict()
v0_dict = v0_filtered.to_dataset_dict()
v1_dict = v1_filtered.to_dataset_dict()
vx_dict = vx_filtered.to_dataset_dict()
talkos_dict = talkos_filtered.to_dataset_dict()

#combining datasets from all runs
sst0_combined = xr.concat(sst0_dict.values(), dim="datasets")
sst1_combined = xr.concat(sst1_dict.values(), dim="datasets")
chl0_combined = xr.concat(chl0_dict.values(), dim="datasets") 
chl1_combined = xr.concat(chl1_dict.values(), dim="datasets") 
chlx_combined = xr.concat(chlx_dict.values(), dim="datasets")
u0_combined = xr.concat(u0_dict.values(), dim="datasets") 
u1_combined = xr.concat(u1_dict.values(), dim="datasets") 
ux_combined = xr.concat(ux_dict.values(), dim="datasets")
v0_combined = xr.concat(v0_dict.values(), dim="datasets") 
v1_combined = xr.concat(v1_dict.values(), dim="datasets") 
vx_combined = xr.concat(vx_dict.values(), dim="datasets")
talkos_combined = xr.concat(talkos_dict.values(), dim="datasets") 

#taking the mean of combined datasets
sst0_ds = sst0_combined.mean(dim="datasets")
sst1_ds = sst1_combined.mean(dim="datasets")
chl0_ds = chl0_combined.mean(dim="datasets")
chl1_ds = chl1_combined.mean(dim="datasets")
chlx_ds = chlx_combined.mean(dim="datasets")
u0_ds = u0_combined.mean(dim="datasets")
u1_ds = u1_combined.mean(dim="datasets")
ux_ds = ux_combined.mean(dim="datasets")
v0_ds = v0_combined.mean(dim="datasets")
v1_ds = v1_combined.mean(dim="datasets")
vx_ds = vx_combined.mean(dim="datasets")
talkos_ds = talkos_combined.mean(dim="datasets")

#wrapper function for lon-lat
def wrapper(ds):
    ds = ds.copy()
    ds = rename_cmip6(ds)
    ds = promote_empty_dims(ds)
    ds = broadcast_lonlat(ds)
    ds = replace_x_y_nominal_lat_lon(ds)
    ds = correct_lon(ds)
    ds = correct_coordinates(ds)
    ds = parse_lon_lat_bounds(ds)
    ds = maybe_convert_bounds_to_vertex(ds)
    ds = maybe_convert_vertex_to_bounds(ds)
    return ds


#function to convert lon-lat from 0-360 to -180-180
def process_dataset(ds, coord):
    ds.coords[coord] = (ds.coords[coord] + 180) % 360 - 180
    return ds.sortby(ds[coord])

#process the ncfiles
pr_sst0 = process_dataset(wrapper(sst0_ds), 'x')
pr_sst1 = process_dataset(wrapper(sst1_ds), 'x')
pr_chl0 = process_dataset(wrapper(chl0_ds), 'x')
pr_chl1 = process_dataset(wrapper(chl1_ds), 'x')
pr_chlx = process_dataset(wrapper(chlx_ds), 'x')
pr_u0 = process_dataset(wrapper(u0_ds), 'x')
pr_u1 = process_dataset(wrapper(u1_ds), 'x')
pr_ux = process_dataset(wrapper(ux_ds), 'x')
pr_v0 = process_dataset(wrapper(v0_ds), 'x')
pr_v1 = process_dataset(wrapper(v1_ds), 'x')
pr_vx = process_dataset(wrapper(vx_ds), 'x')
pr_talkos = process_dataset(wrapper(talkos_preslice), 'x')

# Create a new grid with 1-degree resolution
new_lon = np.arange(-180, 180, 1)
new_lat = np.arange(-90, 90, 1)

# Interpolate onto the new grid
sst0_interp = pr_sst0.interp(x = new_lon, y = new_lat, method = 'linear')
sst1_interp = pr_sst1.interp(x = new_lon, y = new_lat, method = 'linear')
chl0_interp = pr_chl0.interp(x=new_lon, y=new_lat, method='linear')
chl1_interp = pr_chl1.interp(x=new_lon, y=new_lat, method='linear')
chlx_interp = pr_chlx.interp(x=new_lon, y=new_lat, method='linear')
u0_interp = pr_u0.interp(x=new_lon, y=new_lat, method='linear')
u1_interp = pr_u1.interp(x=new_lon, y=new_lat, method='linear')
ux_interp = pr_ux.interp(x=new_lon, y=new_lat, method='linear')
v0_interp = pr_v0.interp(x=new_lon, y=new_lat, method='linear')
v1_interp = pr_v1.interp(x=new_lon, y=new_lat, method='linear')
vx_interp = pr_vx.interp(x=new_lon, y=new_lat, method='linear')
talkos_interp = pr_talkos.interp(x=new_lon, y=new_lat, method='linear')

# Define the extent for cropping
lon_min = 60.00
lon_max = 160.00
lat_min = -70.00
lat_max = -42.00

# Crop the ncfiles
cr_sst0 = sst0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
cr_sst1 = sst1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
cr_chl0 = chl0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
cr_chl1 = chl1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
cr_chlx = chlx_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
ch_u0 = u0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
ch_u1 = u1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
ch_ux = ux_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
ch_v0 = v0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
ch_v1 = v1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
ch_vx = vx_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()
ch_talkos = talkos_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max)).chunk({}).load()

#select surface lev for chl (5.0 and 15.0) and take the mean
cr_chl0 = cr_chl0.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_chl1 = cr_chl1.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_chlx = cr_chlx.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_u0 = ch_u0.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_u1 = ch_u1.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_ux = ch_ux.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_v0 = ch_v0.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_v1 = ch_v1.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_vx = ch_vx.sel(lev = ['5.0', '15.0']).mean(dim = "lev")

# Create a new grid with 0.25-degree resolution
new_lon1 = np.arange(60.00, 160.00, 0.25)
new_lat1 = np.arange(-70.00, -42.00, 0.25)

# Interpolate onto the new grid
sst0 = cr_sst0.interp(x = new_lon1, y = new_lat1, method = 'linear')
sst1 = cr_sst1.interp(x = new_lon1, y = new_lat1, method = 'linear')
chl0 = cr_chl0.interp(x=new_lon1, y=new_lat1, method='linear')
chl1 = cr_chl1.interp(x=new_lon1, y=new_lat1, method='linear')
chlx = cr_chlx.interp(x=new_lon1, y=new_lat1, method='linear')
u0 = cr_u0.interp(x=new_lon1, y=new_lat1, method='linear')
u1 = cr_u1.interp(x=new_lon1, y=new_lat1, method='linear')
ux = cr_ux.interp(x=new_lon1, y=new_lat1, method='linear')
v0 = cr_v0.interp(x=new_lon1, y=new_lat1, method='linear')
v1 = cr_v1.interp(x=new_lon1, y=new_lat1, method='linear')
vx = cr_vx.interp(x=new_lon1, y=new_lat1, method='linear')
talkos = ch_talkos.interp(x=new_lon1, y=new_lat1, method='linear')

#combine sst xarray files
sst = xr.concat([sst0, sst1], dim = 'time')
chl = xr.concat([chlx, chl0, chl1], dim = 'time')
u = xr.concat([ux, u0, u1], dim = 'time')
v = xr.concat([vx, v0, v1], dim = 'time')

#make daily interpolations of chl/phy
chl_int = chl.resample(time='1D').interpolate('linear')
u_int = u.resample(time='1D').interpolate('linear')
v_int = v.resample(time='1D').interpolate('linear')
talkos_int = talkos.resample(time='1D').interpolate('linear')

#slice the time period for study 
sst_slice = sst.sel(time = slice('2000-10-01', '2014-03-31'))
chl_slice = chl_int.sel(time = slice('2000-10-01', '2014-03-31'))
u_slice = u_int.sel(time = slice('2000-10-01', '2014-03-31'))
v_slice = v_int.sel(time = slice('2000-10-01', '2014-03-31'))
talkos_slice = talkos_int.sel(time = slice('2000-10-01', '2014-03-31')

#select only relevant months
months = [10, 11, 12, 1, 2, 3]

sst_nc = sst_slice.sel(time = sst_slice['time'].dt.month.isin(months))
chl_nc = chl_slice.sel(time = chl_slice['time'].dt.month.isin(months))
u_nc = u_slice.sel(time = u_slice['time'].dt.month.isin(months))
v_nc = v_slice.sel(time = v_slice['time'].dt.month.isin(months))
talkos_nc = talkos_slice.sel(time = talkos_slice['time'].dt.month.isin(months))

#calculate speed of currents
curr_nc = np.sqrt(u_nc["uo"]**2 + v_nc["vo"]**2)
#change name of variable
curr_nc.name = 'curr'

#save the ncfiles 
sst_nc.to_netcdf('~/sst_025.nc')
chl_nc.to_netcdf('~/chl_025.nc')
curr_nc.to_netcdf('~/curr_025.nc')
talkos_nc.to_netcdf('~/talkos_025.nc')



  
