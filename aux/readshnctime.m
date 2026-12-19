%% READSHNCTIME - Reads the time coordinate of a spherical-harmonic NetCDF file.
% Use ulmo.nc.readTimeAxis for new callers.
%
% Syntax
%   dates = readshnctime(path)
%
% Input arguments
%   path - NetCDF file written using CREATESHNC.
%
% Output arguments
%   dates - UTC timestamps. Size: (N, 1), datetime.
%
% Created by
%   2026/10/31, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function dates = readshnctime(path)

    dates = ulmo.nc.readTimeAxis(path);
end
