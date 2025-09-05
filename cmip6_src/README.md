# Stochastic emulator and ML debiasing code for MPI model

### 00_preprocess/

**Input:**  
raw CMIP6 data

**Output:**   
(a) 2-D structured grid, including longitude and latitude (clim_grid.mat)  
(b) Global mean temperature

**Instructions for major scripts**:  
**(1) extract_grid.m**  
Read one of the raw netcdf files, read longitude and latitude    
**(2) global_mon_mean_tas.m**   
For each scenario (historical, ssp585, etc.), read monthly mean temperature from raw netcdf files, compute global mean temperature (GMT), then store into .mat file.   
Adjust the "scenario" variable to compute GMT for all the scenarios of interest

**Other scripts**:  
hr_to_dailymax.m   
Extract daily maximum value of temperature / humidity from 3-hour data  
hr_to_dailymax_uv.m   
Read 3-hour u and v at the same time, compute the total wind speed, extract daily maximum, then store the zonal and meridonal component of the maximum wind speed to a new netcdf file

### 01_sEM/
**Input**  
raw CMIP6 data  
**Output**: 
(a) Climatological mean   
(b) Leading PCA modes   
(c) Time series of PCA coefficients   
(d) Emulated time series of PC  
(e) Emulated fields  
(f) Re-formatted Reference data (climatological mean removed), for the convenience of post processing  

**Instructions for major scripts**:  
**(1) input_params.m**  
User-specified parameters, including the path to input data, output locations, number of modes to keep, etc.  
**(2) clim_mean_compute.m**
Read raw netcdf files, compute the climatological mean (averaged over year and ensemble members), store as a new netcdf file.  
**(3) pca_global_mode_compute.m**
Construct spatial covariance matrix, then perform eigen-decomposition to get leading PCA modes  
**pca_global_mode_plot.mm**  
After running "pca_global_mode_compute.m", run this script to check the eigenvalue spectrum and plot the leading mode shapes.

**(4) pca_global_coeff_compute.m**
Read raw MPI data, project onto leading PCA modes, then store the coefficients into a new netcdf file.  
**pca_global_coeff_plot.m**  
After running "pca_global_coeff_compute.m", run this script to plot the time series of PCA coefficients.

**(5) emulation_rom.m**
Training & running the emulator.

**(???) rd_to_fluct_reformat.m**  
Read raw MPI data, remove the climatological mean to compute fluctuations, then save the fluctuation fields into new files.
Each new netcdf file includes U, V, T, Q for a specific year and ensemble member.  

**Functions**  
loaddata_MPI_wrapper.m, MPI_LR_read*.m  
These functions are specificailly designed for reading the MPI data that we downloaded onto svante (the cluster at MIT EAPS)
Modify these functions for your own data.

### utils_stats/

### 02_nudge/

### 03_debias/