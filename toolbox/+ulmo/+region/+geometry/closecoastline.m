%% ulmo.region.geometry.closecoastline - Closes each coastline segment.
% Discards rows with one missing coordinate. A row of two NaNs separates
% segments. Each open segment ends with a copy of its first vertex.
%
% Syntax
%   xy = ulmo.region.geometry.closecoastline(xy)
%   xy = ulmo.region.geometry.closecoastline(lon, lat)
%   [lon, lat] = ulmo.region.geometry.closecoastline(__)
%
% Input arguments
%   xy - Longitude and latitude pairs in degrees.
%       Size: (n, 2).
%   lon, lat - Longitude and latitude columns in degrees.
%       Size: (n, 1) each.
%
% Output arguments
%   xy - Closed segments with one row of NaNs between segments.
%       Size: (m, 2).
%   lon, lat - Longitude and latitude columns of the closed segments.
%       Size: (m, 1) each.
%
% See also
%   ulmo.region.geometry.splitxy, ulmo.region.geometry.joinxy

function varargout = closecoastline(varargin)

    if nargin == 1
        lonlat = varargin{1};
    elseif nargin == 2
        lonlat = [varargin{1}, varargin{2}];
    end

    % remove coordinates with ONLY ONE NaN
    lonlat = lonlat(all(isnan(lonlat), 2) | all(~isnan(lonlat), 2), :);

    % Split coastlines into separate segments based on NaNs
    lonlatSplit = ulmo.region.geometry.splitxy(lonlat);

    % Close each segment
    for iCell = 1:length(lonlatSplit)

        if any(lonlatSplit{iCell}(1, :) ~= lonlatSplit{iCell}(end, :))
            lonlatSplit{iCell} = ...
                [lonlatSplit{iCell}; lonlatSplit{iCell}(1, :)];
        end

    end

    % Join the segments back together
    lonlatClosed = ulmo.region.geometry.joinxy(lonlatSplit);

    if nargout == 1
        varargout{1} = lonlatClosed;
    elseif nargout == 2
        varargout{1} = lonlatClosed(:, 1);
        varargout{2} = lonlatClosed(:, 2);
    end

end
