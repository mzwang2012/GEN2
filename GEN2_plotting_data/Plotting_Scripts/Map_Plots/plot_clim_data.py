import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import cmocean as cmo
from mpl_toolkits.basemap import Basemap


def plot_clim_data(latitudes,longitudes,data,data_ref,save_path,title_text,cb_label,limit_type):
    """
        latitudes  : list[float]        : 1D array in [-90,90] ordered corresponding to data.shape[0]
        longitudes : list[float]        : 1D array in [0,360] ordered corresponding to data.shape[1]
        data       : list[list[float]]  : 2D array corrensponding to latitudes and longitudes
        save_path  : str                : path to save file (i.e. ./path/filename.png)
    """

    # Create the map
    plt.figure(figsize=(10, 7))
    m = Basemap(projection='moll', resolution='c', lat_0=0, lon_0=0)

    # Draw coastlines and countries for better map context
    m.drawcoastlines() # uncomment this line to draw coastlines
    # m.drawcountries() # uncomment this line to draw country lines

    # Convert latitude and longitude to map projection coordinates
    lon, lat = np.meshgrid(longitudes, latitudes)
    x, y = m(lon, lat)

    # Plot the data
    # Choose your colormap and display the data
    mc = np.max(abs(data_ref)) 
    if limit_type == 'sym':
        c = m.pcolormesh(x, y, data, shading='auto', cmap='coolwarm')
        plt.clim(-mc,mc) 
    elif limit_type == 'pos':
        c = m.pcolormesh(x, y, data, shading='auto', cmap=cmo.cm.dense)
        plt.clim(0,0.85*mc) 
    elif limit_type == 'sym1':
        c = m.pcolormesh(x, y, data, shading='auto', cmap='coolwarm')
        plt.clim(-1,1) 
    
    # c = m.pcolormesh(x, y, data, shading='auto', cmap='coolwarm')
    







    # Add a colorbar
    cbar = plt.colorbar(c, label=cb_label, location='bottom', shrink=0.7)
    cbar.ax.tick_params(labelsize=20)
    
    # Title and labels
    plt.title(title_text)
    plt.savefig(save_path, format='png', dpi=1800)
