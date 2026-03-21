# GEN2: A Generative Prediction-Correction Framework for Long-time Emulations of Spatially-Resolved Climate Extremes

Mengze Wang, Benedikt Barthel Sorensen, Themistoklis Sapsis
Reference: https://arxiv.org/abs/2508.15196

## File structure:

### era5_src/    
code for emulating ERA5 data
### mpi_uvtq_src/   
code for emulating CMIP6 data
### mpi_uvtq_data/  
sample data for running part of the CMIP6 code
### mpi_uvtq_figs/  
sample figures for CMIP6
### GEN2_plotting_data/
statistics data and scripts for making figures in the manuscript

### _Example scripts that can run on a laptop:_
_Free-running emulation:_  <br>
mpi_uvtq_src/01_sEM/emulation_rom.m        <br>
 _Nudged emulation:_  <br>
mpi_uvtq_src/02_nudge/emulation_nudge.m     <br>
 _Generating plots in the manuscript:_  <br>
GEN2_plotting_data/Plotting_Scripts/*.m    <br>

Note: GEN2_paper_plots_regional_pdfs.m require reading larger data files, which are available here: <br>
https://www.dropbox.com/scl/fo/scfvywk1nwywbu9c4h9cr/AFKXuhon7LXTRLbaX7WAIVQ?rlkey=ung4whj3omtf2w3zwsk18q608&dl=0

## Instructions for the source code (use mpi_uvtq_src/ as an example)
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

**(6) coeff_to_full_field.m**
Combine PCA coefficients with mode shapes to get the full fields.

**(7) rd_to_fluct_reformat.m**  
Read raw MPI data, remove the climatological mean to compute fluctuations, then save the fluctuation fields into new files.
Each new netcdf file includes U, V, T, Q for a specific year and ensemble member.  

**Functions**  
loaddata_MPI_wrapper.m, MPI_LR_read*.m  
These functions are specificailly designed for reading the MPI data that we downloaded onto svante (the cluster at MIT EAPS)
Modify these functions for your own data.



### 02_nudge/
**Input**  
Reference PCA coefficients, global mean temperature
**Output**: 
(a) Nudged time series of PCA coefficients
(b) Nudged fields  
(c) Nudged & local stats corrected fields. The local stats are enforced to be the same as free-running emulation fields

**(1) emulation_nudge.m** 
Run conditional Gaussian emulation with nudging. Then plot the time series of PCA coefficients for comparison.
**(2) coeff_to_full_field.m** 
Transform nudged PCA coefficients to fields
**(3) Lnudge_fullyear.m**
Read nudged field and free-running emulation field, then compute the local stats (mean and variance) of the nudged field, and enforce the local stats to be the same as the free-running emulation fields.

### 03_debias/
Conditional Diffusion model code, adapted from https://github.com/CliMA/CliMAgen.jl
Use Julia/1.10.10 or lower
Not tested with Julia/1.11.x or hgher

**Training Data**  
Nudged fields and the corresponding reference data
**Testing data**: 
Free-running emulation fields.
Final output is the debiased fields

**(1) normalize/nc_to_hdf5.m**
Stacking netcdf files of diffferent years into a single hdf5 file.

**(2) normalize/normalize_train.m**
Normalize the training data. 
Specifically, remove the global mean of each variable and normalize by 2*std

**(3) normalize/normalize_test.m**
Normalize the testing data.

**(4) diffusion_model/run/training_context.jl**
Julia code for training the diffusion model.
Set "batchsize" in Experiment.toml to 8
Use the following command to run the training:
julia --project -e 'using Pkg; Pkg.instantiate(); include("training_context.jl"); main()' 

**(5) diffusion_model/run/analysis_context_loop.jl**
Julia code for sampling from the trained diffusion model.
Use the following command to run the analysis:
julia --project -e 'using Pkg; Pkg.instantiate(); include("analysis_context_loop.jl"); main()'

**(6) normalize/hdf5_to_nc_loop.m**
Convert the hdf5 file to netcdf file for each year and ensemble member.

### 04_postprocess/

**Input**
Reference data, free-running emulation fields, debiased fields

**Output**
Local Statistics, PDFs, two-point correlations, etc.
