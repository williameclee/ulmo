%% FORMATLONTICKS - Formats longitude tick labels on the x-axis.
%
% Syntax
%   ulmo.plot.formatlonticks()
%   ulmo.plot.formatlonticks(lon)
%   ulmo.plot.formatlonticks(ax)
%   ulmo.plot.formatlonticks(ax, lon)
%   labels = ulmo.plot.formatlonticks(__)
%
% Input arguments
%   ax (optional) - Target axes. Defaults to the current axes.
%   lon (optional) - Longitude tick positions in degrees, supplied as a numeric
%       vector or cell array. Defaults to the existing x-axis ticks.
%
% Output arguments
%   labels - Character vector for one tick or cell array of character
%       vectors for multiple ticks. Requesting this output sets the tick
%       positions and returns the labels without applying them.
%
% See also
%   ulmo.plot.formatlatticks
%
% Last modified by
%   2026/09/25, williameclee@arizona.edu (@williameclee)

function varargout = formatlonticks(varargin)

    if nargin > 0 && isa(varargin{1}, 'matlab.graphics.axis.Axes')
        ax = varargin{1};
        varargin(1) = [];
    else
        ax = nan;
    end

    ip = inputParser;
    addOptional(ip, 'lon', [], @(x) isnumeric(x) || iscell(x));
    parse(ip, varargin{:});
    lon = ip.Results.lon;

    if iscell(lon)
        lon = cell2mat(lon);
    elseif isempty(lon)

        if isnumeric(ax) && isnan(ax)
            lon = xticks;
        else
            lon = xticks(ax);
        end

    end

    if isnumeric(ax) && isnan(ax)
        xticks(lon)
    else
        xticks(ax, lon)
    end

    if isscalar(lon)
        lonL = formatlontick(lon, nan);
    elseif isnumeric(lon) || iscell(lon)

        if iscell(lon)
            lon = cell2mat(lon);
        end

        minDiff = min(diff(lon));

        if minDiff >= 1
            sigNum = 0;
        else
            sigNum = ceil(-log10(minDiff));
        end

        lonL = arrayfun(@(x) formatlontick(x, sigNum), lon, 'UniformOutput', false);
    else
        error('Invalid input type %s', class(lon));
    end

    if nargout > 0
        varargout = {lonL};
        return
    end

    clear varargout

    if isnumeric(ax) && isnan(ax)
        xticklabels(lonL)
    else
        xticklabels(ax, lonL)
    end

end

%% Subfunctions
function lonL = formatlontick(lon, sigNum)

    lon = mod(lon + 180, 360) - 180;

    if isnan(sigNum)
        lonL = num2str(abs(lon));
    else
        lonL = sprintf(['%0.', num2str(sigNum), 'f'], abs(lon));
    end

    lonL = num2str(lonL);

    if lon > 0
        lonL = [lonL, '°E'];
    elseif lon < 0
        lonL = [lonL, '°W'];
    else
        lonL = '0°';
    end

end
