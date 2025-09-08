# -*- coding: utf-8 -*-
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""

@author: Benedikt Barthel Sorensen <bbarthel@mit.edu>
"""

import sys # Imported to read input from command line.
import numpy as np
import scipy.io as sio
import scipy.signal as scs
import os
import xarray as xr
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap
from plot_clim_data import *

#%%
data_set = 'era5'
var = 'U'
cb_label = 'm/s'
var_index = 1


#%% Load Data
cb_label0 = ''
domain = sio.loadmat('../../GEN2_Results/clim_grid_era5.mat')
lat = domain.get("lat_struct")[1,:]
lon = domain.get("lon_struct")[:,1]
data1 = sio.loadmat('../../GEN2_Results/stats_UVTQ_era5_500modes_rd_1979_2018_1_365.mat')
data2 = sio.loadmat('../../GEN2_Results/stats_UVTQ_era5_500modes_lsdm_1979_2018_1_365.mat')


#%% Standard Deviation
save_path1 = '../../Plots/RD_STD_ERA5_'+var+ '.png'
save_path2 = '../../Plots/ML_STD_ERA5_'+var+ '.png'
title_text1 = 'Standard Deviation RD'
title_text2 = 'Standard Deviation ML'


mode1 = data1.get("local_std")
mode2 = data2.get("local_std")
mode1 = np.transpose(mode1[:,:,var_index -1])
mode2 = np.transpose(mode2[:,:,var_index -1])
plot_clim_data(lat,lon,mode1,mode1,save_path1,title_text1,cb_label,'pos')
plot_clim_data(lat,lon,mode2,mode1,save_path2,title_text2,cb_label,'pos')




#%% 97.5% Quantile
save_path1 = '../../Plots/RD_Q975_ERA5_'+var+ '.png'
save_path2 = '../../Plots/ML_Q975_ERA5_'+var+ '.png'
title_text1 = '97.5 Quantile RD'
title_text2 = '97.5 Quantile ML'

mode1 = data1.get("qntl_975")
mode2 = data2.get("qntl_975")
mode1 = np.transpose(mode1[:,:,var_index -1])
mode2 = np.transpose(mode2[:,:,var_index -1])
plot_clim_data(lat,lon,mode1,mode1,save_path1,title_text1,cb_label,'pos')
plot_clim_data(lat,lon,mode2,mode1,save_path2,title_text2,cb_label,'pos')



#%% Skewness
save_path1 = '../../Plots/RD_SKEW_ERA5_'+var+ '.png'
save_path2 = '../../Plots/ML_SKEW_ERA5_'+var+ '.png'
title_text1 = 'Skewness RD'
title_text2 = 'Skewness ML'

mode1 = data1.get("local_skew")
mode2 = data2.get("local_skew")
mode1 = np.transpose(mode1[:,:,var_index -1])
mode2 = np.transpose(mode2[:,:,var_index -1])
plot_clim_data(lat,lon,mode1,mode1,save_path1,title_text1,cb_label0,'pos')
plot_clim_data(lat,lon,mode2,mode1,save_path2,title_text2,cb_label0,'pos')


#%% Kurtosis
save_path1 = '../../Plots/RD_KURT_ERA5_'+var+ '.png'
save_path2 = '../../Plots/ML_KURT_ERA5_'+var+ '.png'
title_text1 = 'Kurtosis RD'
title_text2 = 'Kurtosis ML'

mode1 = data1.get("local_kurt")
mode2 = data2.get("local_kurt")
mode1 = np.transpose(mode1[:,:,var_index -1])
mode2 = np.transpose(mode2[:,:,var_index -1])
plot_clim_data(lat,lon,mode1,mode1,save_path1,title_text1,cb_label0,'pos')
plot_clim_data(lat,lon,mode2,mode1,save_path2,title_text2,cb_label0,'pos')































#%%
#save_path = '../../Plots/pod_mode_6_T.png'
#data = sio.loadmat('pca_modes.mat')
#mode = data.get("mode_T")
#lon = np.linspace(0,360,num = 192)-180
#lat = np.linspace(-90,90,num = 96)
#plot_clim_data(lat,lon,np.transpose(mode[:,:,5]),save_path)



