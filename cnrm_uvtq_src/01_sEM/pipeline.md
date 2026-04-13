1. Run clim_mean_compute.m to compute the climatological mean & global averaged standard deviation
2. Run pca_global_mode_compute.m, set flag to 1 first to compute covariance matrix, then set to 2 to compute PCA modes
3. Run pca_global_mode_plot.m to plot the eigenvalue spectrum and the leading mode shapes
4. Modify pca_global_coeff_compute.m to compute the PCA coefficients
5. python3 submit_coeff_jobs.py to run the script in parallel and store the coefficients.
   Note: you need to change the "scenario" to "historical" first, then to "ssp585".
6. Run emulation_rom.m to train the emulator
7. Run rd_to_fluct_reformat.m to convert the full fields to fluctuation fields