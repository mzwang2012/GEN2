0. Make sure nudged and rescaled data are ready from 02_nudge/
Check "flag_circshift" in input_params.m !!!

1.1 Run nc_to_hdf5.m to transform the training data we need into a single hdf5 file
1.2 Run normalize_train.m to normalize the training data
1.3 Run verify_normalize.m to visualize the normalized data

2.1 Run nc_to_hdf5_loop.m to transform the testing data we need into a single hdf5 file
2.2 Run normalize_test_loop.m to normalize the testing data
2.3 Run verify_normalize.m to visualize the normalized data

3.1 Run hdf5_to_nc_loop.m to transform the normalized data back into nc files
3.2 Run verify_hdf5_to_nc.m to visualize the nc files