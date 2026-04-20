function data_fullyear = loaddata_sEM(opt, path, folder_dm, year_read, variable, param)
%LOADDATA_SEM  Load one year of a single variable from NetCDF.
%
%   data_fullyear = loaddata_sEM(opt, path, folder_dm, year_read, variable, param)
%
%   Inputs:
%     opt        - data type: 'rd', 'cr', 'rnu', 'lsnu', 'lqnu', 'dm', 'lsdm'
%     path       - root data directory (folder_parent)
%     folder_dm  - ML output subfolder (only used when opt == 'dm')
%     year_read  - year to read
%     variable   - variable name ('U', 'V', 'T', or 'Q')
%     param      - struct with fields:
%                    .tau      - nudging timescale (hours)
%                    .scenario - scenario string (uppercase, e.g. 'SSP585')
%                    .member   - ensemble member index

    tau      = param.tau;
    scenario = param.scenario;
    member   = param.member;

    if(strcmp(opt,'rd'))
        file_input = strcat(path, 'nudging_data_R/', scenario, '/', ...
            scenario, 'F_Ref_Level71_Year', num2str(year_read,'%d'), ...
            '_240x120_k4_r', num2str(member,'%02d'), '.nc');

    elseif(strcmp(opt,'cr'))
        file_input = strcat(path, 'nudging_data_R/', scenario, '/', ...
            scenario, 'F_Free_Level71_Year', num2str(year_read,'%d'), ...
            '_240x120_k4_r', num2str(member,'%02d'), '.nc');

    elseif(strcmp(opt,'rnu'))
        file_input = strcat(path, 'DM_Results/', ...
            scenario, 'F_Rnudged_Tau', num2str(tau,'%02d'), '_Struct/', ...
            scenario, 'F_Rnudged_Tau', num2str(tau,'%02d'), '_Level71_Year', ...
            num2str(year_read,'%d'), '_240x120_k4_r', num2str(member,'%02d'), '.nc');

    elseif(strcmp(opt,'lsnu'))
        file_input = strcat(path, 'DM_Results/', ...
            scenario, 'F_LSnudged_Tau', num2str(tau,'%02d'), '_Struct/', ...
            scenario, 'F_LSnudged_Tau', num2str(tau,'%02d'), '_Level71_Year', ...
            num2str(year_read,'%d'), '_240x120_k4_r', num2str(member,'%02d'), '.nc');

    elseif(strcmp(opt,'lqnu'))
        file_input = strcat(path, 'DM_Results/', ...
            scenario, 'F_LQnudged_Tau', num2str(tau,'%02d'), '_Struct/', ...
            scenario, 'F_LQnudged_Tau', num2str(tau,'%02d'), '_Level71_Year', ...
            num2str(year_read,'%d'), '_240x120_k4_r', num2str(member,'%02d'), '.nc');

    elseif(strcmp(opt,'dm') || strcmp(opt,'lsdm'))
        file_input = strcat(path, 'DM_Results/', folder_dm, scenario, '/', ...
            scenario, 'F_FreeML_Level71_Year', num2str(year_read,'%d'), ...
            '_240x120_k4_Tau', num2str(tau,'%02d'), '_r', num2str(member,'%02d'), '.nc');

    else
        error('Unknown opt: %s. Valid options: rd, cr, rnu, lsnu, lqnu, dm, lsdm', opt);
    end

    data_fullyear = ncread(file_input, variable);
end
