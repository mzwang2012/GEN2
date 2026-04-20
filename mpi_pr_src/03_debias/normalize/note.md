data_1.1_2.0_0.0_0.0
    The first four channels are Precipitation of ERA5 data (clim mean removed)
    The last four channels are Precipitation of
    nudged & spectra corrected emulator, tau = 6 hours

    I computed the global mean of each channel, and removed the global mean from the training data.
    Then the training data are standardized by (2*std), where std is the global standard deviation.
    Note that each channel is standardized by their own std.
    1950-2100 (SSP585) data
    sigma_max = 121.2

data_1.2_*
    The first four channels are Precipitation of ERA5 data (clim mean removed)
    The last four channels are Precipitation of
    nudged & mean-std corrected emulator, tau = 6 hours
    sigma_max = 121.2

    Also trie different tau, because the mean and std are enforced to equal sEM,
    mean_std_scale.mat is exactly the same for different tau. 
    
data_1.3_*
    The first four channels are U, V, T, Q of ERA5 data (clim mean removed)
    The last four channels are U, V, T, Q of
    nudged & quantile corrected emulator, tau = 6 hours

data_1.2_2.0_gamma_delta

    gamma >= 1.0: Reference & Free-running data
    gamma: 1.x, SSP585
           2.x, SSP370
           3.x, SSP245
           4.x, SSP126
           x.0, r1
           x.1, r2
           x.2, r3
           x.3, r4
           x.4, r5
           x.5, r6
           x.6, r7
           x.7, r8
           x.8, r9
           x.9, r10
     delta: 0.0   1950-2100 data
            8.0   1950-1959 data
            8.1   1960-1969 data
            8.2   1970-1979 data
            8.3   1980-1989 data
            8.4   1990-1999 data
            8.5   2000-2009 data
            8.6   2010-2019 data
            8.7   2020-2029 data
            8.8   2030-2039 data
            8.9   2040-2049 data
            9.0   2050-2059 data
            9.1   2060-2069 data
            9.2   2070-2079 data
            9.3   2080-2089 data
            9.4   2090-2099 data


! Old note
data_1.1_2.0_1.0_0.0
    Model is trained using 1.1_2.0_0.0_0.0 data
    Context: 2007-2014 free-running data
    WARNING: This dataset used the same normalization as data_1.0_2.0_1.0_0.0
    Probably needs to fix this in the future

data_1.1_2.0_1.1_0.0
    Model is trained using 1.1_2.0_0.1_0.0 data
    Context: 1979-1986 free-running data

data_1.1_2.0_1.2_0.0
    Use model trained on 1.1_2.0_0.0_0.0
    Test on 1987-1994 free-running emulation data

data_1.1_2.0_1.3_0.0
    Use model trained on 1.1_2.0_0.0_0.0
    Test on 1995-2002 free-running emulation data

data_1.1_2.0_1.4_0.0
    Use model trained on 1.1_2.0_0.0_0.0
    Test on 2003-2006 free-running emulation data

data_1.1_2.0_1.5_0.0
    Use model trained on 1.1_2.0_0.0_0.0
    Test on 2015-2018 free-running emulation data

-----------------------------------------------------------
data_2.1_2.0_0.0_0.0
    The first four channels are U, V, T, Q of ERA5 data (clim mean removed)
    The last four channels are U, V, T, Q of nudged & spectra corrected emulator
    tau = 99 (adaptively adjusted for different modes)

    I computed the global mean of each channel, and removed the global mean from the training data.
    Then the training data are standardized by (2*std), where std is the global standard deviation.
    Note that each channel is standardized by their own std.
    2007-2014 data
    sigma_max = 335.0


Note: When apply diffusion model to contexts that are different from the training data, create a new output_xxx folder,
    and copy the following files under the new folder:
    1. checkpoint.bson
    2. losses.txt