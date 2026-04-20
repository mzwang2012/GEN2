1. Run emulation_nudge.m
2. Modify coeff_to_full_field.m and copy to coeff_to_full_field_001.m
3. pip3 submit_netcdf_jobs.py
4. Run Lnudge_fullyear to enforce the correct mean and std

5. For testing, modify the parameters in "input_params.m", e.g. scenario, n_ens_pred etc.
   Then run "../01_sEM/emulation_rom.m", "coeff_to_full_field"
   Also need to run "../01_sEM/rd_to_fluct_reformat.m"