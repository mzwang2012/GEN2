Code and Data to reproduce results in Wang, Barthel Sorensen, and Sapsis (2025)

1. DATA
Data to generate results is stored in "/Statistics/" and "/GEN2_Results"

2. Code
Matlab and Python needed scripts to generate results are stored in "/Plotting_Scripts/"

There are 6 Matlab scripts named "GEN2_paper_plots_xxx.m" where xxx = "regional_pdfs", "global_pdf", "joint_pdf", "covariances", "correlations", and "Kiladis_spectrum"

These have an option in the first few lines

data_set = xxx, where xxx = 'era4', 'ssp126', 'ssp585'

The globe map plots such as in figure 2 are generated using Python script "GEN2_paper_plots_era5_maps.m" in "/Scripts/Map_Plots/"

