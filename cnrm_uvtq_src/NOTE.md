The source code was modified from a directory on Svante cluster.
Location: /home/mzwang/CNRM_project_uvtq/emulator_240x120/

For temperature, we are using "tasmax" variable that is directly downloaded from CMIP6 and projected.
This is different from wind speed and specific humidity, whose daily max are calculated from 3-hour data.
I tried dowloading the 3-hour temperature data from CMIP6, but the wget file seems having trouble connecting to the server.

Also, we train the emulator on historical + SSP585 and test on SSP126. We didn't test on SSP245 and SSP370 since tasmax data are not available for these files.