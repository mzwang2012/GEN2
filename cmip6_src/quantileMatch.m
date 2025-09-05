function nu_adj = quantileMatch(data_nu, data_cr)
    %QUANTILEMATCH  Adjust data_nu so that its empirical quantiles
    %               match those of data_cr (quantile mapping).
    %
    % nu_adj  – adjusted version of data_nu
    % data_nu – column or row vector to be transformed
    % data_cr – reference sample whose distribution you want to match
    % nLevels – (optional) number of quantile levels used for the
    %           piece‑wise‑linear map (default 1000)
    
        % if nargin < 3 || isempty(nLevels)
        %     nLevels = 1000;                    % ♦ increase if you want a finer map
        % end
    
        % --- clean up and force column vectors --------------------------------
        % data_nu = data_nu(:);   data_cr = data_cr(:);
        % data_nu = data_nu(~isnan(data_nu));             % drop NaNs
        % data_cr = data_cr(~isnan(data_cr));
    
        % --- build the transfer function --------------------------------------
        % p        = linspace(0,1,nLevels+2);   p = p(2:end-1);   % exclude 0 and 1
        [p,~] = ecdf(data_nu(:));
        q_nu     = quantile(data_nu,p);                      % empirical quantiles of nu
        q_cr     = quantile(data_cr,p);                      % empirical quantiles of cr
    
        % --- apply it ----------------------------------------------------------
        nu_adj = interp1(q_nu, q_cr, data_nu, 'linear', 'extrap');
    
        % (optional) saturate instead of extrapolate outside range:
        % nu_adj(data_nu < q_nu(1))  = q_cr(1);
        % nu_adj(data_nu > q_nu(end)) = q_cr(end);
    end
    