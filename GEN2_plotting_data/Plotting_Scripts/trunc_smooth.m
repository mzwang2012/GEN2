function [xo,yo] = trunc_smooth(x,y,window,thresh)


% Do Nothing
% xo = x; yo = y;

% Truncate and Smooth Data 
y(y<thresh) = nan;
yo = smoothdata(y,'movmean',window,'includenan');
% yo(isnan(yo)) = thresh;
xo = x;



% SmoothLog pdf directly
% ymin = 1e-10;
% y(y==0) = ymin;
% yo = exp(smooth(log(y),window));
% xo = x;
% 













end