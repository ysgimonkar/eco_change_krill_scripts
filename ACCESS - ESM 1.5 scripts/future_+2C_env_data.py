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

sst_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "tos", frequency = "mon", time_range = ["201501-210012"])
chl0_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "chl", frequency = "mon", time_range = ["202501-203412"])
chl1_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "chl", frequency = "mon", time_range = ["203501-204412"])
u0_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "uo", frequency = "mon", time_range = ["202501-203412"])
u1_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "uo", frequency = "mon", time_range = ["203501-204412"])
v0_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "vo", frequency = "mon", time_range = ["202501-203412"])
v1_filtered = esm_datastore.search(realm="ocean", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "vo", frequency = "mon", time_range = ["203501-204412"])
talkos0_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "talk*", frequency = "mon", time_range = ["202501-203412"])
talkos1_filtered = esm_datastore.search(realm="ocnBgchem", source_id = "ACCESS-ESM1-5", experiment_id = "ssp585", file_type = "f", variable_id = "talk*", frequency = "mon", time_range = ["203501-204412"])

#sst_filtered.df.head(40)

#load the dataset
sst_dict = sst_filtered.to_dataset_dict()
chl0_dict = chl0_filtered.to_dataset_dict()
chl1_dict = chl1_filtered.to_dataset_dict()
u0_dict = u0_filtered.to_dataset_dict()
u1_dict = u1_filtered.to_dataset_dict()
v0_dict = v0_filtered.to_dataset_dict()
v1_dict = v1_filtered.to_dataset_dict()
talkos0_dict = talkos0_filtered.to_dataset_dict()
talkos1_dict = talkos1_filtered.to_dataset_dict()

#combining datasets from all runs
sst_combined = xr.concat(sst_dict.values(), dim="datasets")
chl0_combined = xr.concat(chl0_dict.values(), dim="datasets")
chl1_combined = xr.concat(chl1_dict.values(), dim="datasets")
u0_combined = xr.concat(u0_dict.values(), dim="datasets")
u1_combined = xr.concat(u1_dict.values(), dim="datasets")
v0_combined = xr.concat(v0_dict.values(), dim="datasets")
v1_combined = xr.concat(v1_dict.values(), dim="datasets")
talkos0_combined = xr.concat(talkos0_dict.values(), dim="datasets")
talkos1_combined = xr.concat(talkos1_dict.values(), dim="datasets")

#taking the mean of combined datasets
sst_ds = sst_combined.mean(dim="datasets")
chl0_ds = chl0_combined.mean(dim="datasets")
chl1_ds = chl1_combined.mean(dim="datasets")
u0_ds = u0_combined.mean(dim="datasets")
u1_ds = u1_combined.mean(dim="datasets")
v0_ds = v0_combined.mean(dim="datasets")
v1_ds = v1_combined.mean(dim="datasets")
talkos0_ds = talkos0_combined.mean(dim="datasets")
talkos1_ds = talkos1_combined.mean(dim="datasets")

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
pr_sst = process_dataset(wrapper(sst_ds), 'x')
pr_chl0 = process_dataset(wrapper(chl0_ds), 'x')
pr_chl1 = process_dataset(wrapper(chl1_ds), 'x')
pr_u0 = process_dataset(wrapper(u0_ds), 'x')
pr_u1 = process_dataset(wrapper(u1_ds), 'x')
pr_v0 = process_dataset(wrapper(v0_ds), 'x')
pr_v1 = process_dataset(wrapper(v1_ds), 'x')
pr_talkos0 = process_dataset(wrapper(talkos0_ds), 'x')
pr_talkos1 = process_dataset(wrapper(talkos1_ds), 'x')

# Create a new grid with 1-degree resolution
new_lon = np.arange(-180, 180, 1)
new_lat = np.arange(-90, 90, 1)

# Interpolate onto the new grid
sst_interp = pr_sst.interp(x = new_lon, y = new_lat, method = 'linear')
chl0_interp = pr_chl0.interp(x = new_lon, y = new_lat, method = 'linear')
chl1_interp = pr_chl1.interp(x = new_lon, y = new_lat, method = 'linear')
u0_interp = pr_u0.interp(x = new_lon, y = new_lat, method = 'linear')
u1_interp = pr_u1.interp(x = new_lon, y = new_lat, method = 'linear')
v0_interp = pr_v0.interp(x = new_lon, y = new_lat, method = 'linear')
v1_interp = pr_v1.interp(x = new_lon, y = new_lat, method = 'linear')
talkos0_interp = pr_talkos0.interp(x = new_lon, y = new_lat, method = 'linear')
talkos1_interp = pr_talkos1.interp(x = new_lon, y = new_lat, method = 'linear')

# Define the extent for cropping
lon_min = 60
lon_max = 160
lat_min = -70
lat_max = -42

# Crop the ncfiles
cr_sst = sst_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_chl0 = chl0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_chl1 = chl1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_u0 = u0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_u1 = u1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_v0 = v0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_v1 = v1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_talkos0 = talkos0_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_talkos1 = talkos1_interp.sel(x=slice(lon_min, lon_max), y=slice(lat_min, lat_max))
cr_chl0 = cr_chl0.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_chl1 = cr_chl1.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_u0 = cr_u0.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_u1 = cr_u1.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_v0 = cr_v0.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_v1 = cr_v1.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_talkos0 = cr_talkos0.sel(lev = ['5.0', '15.0']).mean(dim = "lev")
cr_talkos1 = cr_talkos1.sel(lev = ['5.0', '15.0']).mean(dim = "lev")

# Create a new grid with 0.25-degree resolution
new_lon1 = np.arange(60, 160, 0.25)
new_lat1 = np.arange(-70, -42, 0.25)

# Interpolate onto the new grid
sst = cr_sst.interp(x = new_lon1, y = new_lat1, method = 'linear')
chl0 = cr_chl0.interp(x = new_lon1, y = new_lat1, method = 'linear')
chl1 = cr_chl1.interp(x = new_lon1, y = new_lat1, method = 'linear')
u0 = cr_u0.interp(x = new_lon1, y = new_lat1, method = 'linear')
u1 = cr_u1.interp(x = new_lon1, y = new_lat1, method = 'linear')
v0 = cr_v0.interp(x = new_lon1, y = new_lat1, method = 'linear')
v1 = cr_v1.interp(x = new_lon1, y = new_lat1, method = 'linear')
talkos0 = cr_talkos0.interp(x = new_lon1, y = new_lat1, method = 'linear')
talkos1 = cr_talkos1.interp(x = new_lon1, y = new_lat1, method = 'linear')

#combine sst xarray files
chl = xr.concat([chl0, chl1], dim = 'time')
u = xr.concat([u0, u1], dim = 'time')
v = xr.concat([v0, v1], dim = 'time')
talkos = xr.concat([talkos0, talkos1], dim = 'time')

#slice the time period for study 
sst_slice = sst.sel(time = slice('2034-10', '2044-03'))
chl_slice = chl.sel(time = slice('2034-10', '2044-03'))
u_slice = u.sel(time = slice('2034-10', '2044-03'))
v_slice = v.sel(time = slice('2034-10', '2044-03'))
talkos_slice = talkos.sel(time = slice('2034-10', '2044-03'))

#select only relevant months
months = [10, 11, 12, 1, 2, 3]

sst_mn = sst_slice.sel(time = sst_slice['time'].dt.month.isin(months))
chl_mn = chl_slice.sel(time = chl_slice['time'].dt.month.isin(months))
u_mn = u_slice.sel(time = u_slice['time'].dt.month.isin(months))
v_mn = v_slice.sel(time = v_slice['time'].dt.month.isin(months))
talkos_mn = talkos_slice.sel(time = talkos_slice['time'].dt.month.isin(months))

#calculate speed of currents
curr_mn = np.sqrt(u_mn["uo"]**2 + v_mn["vo"]**2)

#change name of variable
curr_mn.name = 'curr'

sst_nc = sst_mn.mean(dim = 'time').chunk({}).load()
chl_nc = chl_mn.mean(dim = 'time').chunk({}).load()
curr_nc = curr_mn.mean(dim = 'time').chunk({}).load()
talkos_nc = talkos_mn.mean(dim = 'time').chunk({}).load()

#save the ncfiles 
sst_nc.to_netcdf('/home/581/yg8788/ACCESS_future/sst_585_2degree.nc')
chl_nc.to_netcdf('/home/581/yg8788/ACCESS_future/chl_585_2degree.nc')
curr_nc.to_netcdf('/home/581/yg8788/ACCESS_future/curr_585_2degree.nc')
talkos_nc.to_netcdf('/home/581/yg8788/ACCESS_future/talkos_585_2degree.nc')
