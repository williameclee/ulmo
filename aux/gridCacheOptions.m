%% GRIDCACHEOPTIONS - Keeps explicit grid options for SSH and steric cache filenames.
% A default spacing or longitude centre must not add a suffix to the filename.
%
% Syntax
%   [gridSize, lonOrigin] = gridCacheOptions(gridSize, lonOrigin)
%
% Input arguments
%   gridSize - Spacing in degrees, [spacing, longitudeCentre] or [].
%       SSH and steric readers ignore NaN spacing with a warning.
%   lonOrigin - Longitude centre in degrees east or [].
%
% Output arguments
%   gridSize - Supplied spacing or [] when omitted.
%   lonOrigin - Supplied longitude centre or [] when omitted.
%
% See also
%   ssh2lonlatt, steric2lonlatt, ulmo.grid.resolveGridSpecs
%
% Created by
%   2026/12/18, En-Chi Lee (williameclee@gmail.com)

function [gridSize, lonOrigin] = gridCacheOptions(gridSize, lonOrigin)

if numel(gridSize) == 2 && isempty(lonOrigin)
    lonOrigin = gridSize(2);
    gridSize = gridSize(1);
end

if isscalar(gridSize) && isnan(gridSize)
    warning('ULMO:InvalidMeshSize', 'Mesh size is NaN, argument ignored.');
    gridSize = [];
end
end
