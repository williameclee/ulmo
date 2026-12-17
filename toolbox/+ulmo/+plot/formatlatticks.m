%% FORMATLATTICKS - Formats latitude tick labels on the y-axis.
%
% Syntax
%   ulmo.plot.formatlatticks()
%   ulmo.plot.formatlatticks(lat)
%   ulmo.plot.formatlatticks(ax)
%   ulmo.plot.formatlatticks(ax, lat)
%   labels = ulmo.plot.formatlatticks(__)
%
% Input arguments
%   ax (optional) - Target axes. Defaults to the current axes.
%   lat (optional) - Latitude tick positions in degrees, supplied as a numeric
%       vector or cell array. Defaults to the existing y-axis ticks.
%
% Output arguments
%   labels - Character vector for one tick or cell array of character
%       vectors for multiple ticks. Requesting this output sets the tick
%       positions and returns the labels without applying them.
%
% See also
%   ulmo.plot.formatlonticks
%
% Last modified by
%   2024/10/11, williameclee@arizona.edu (@williameclee)

function varargout = formatlatticks(varargin)

    if nargin > 0 && isa(varargin{1}, 'matlab.graphics.axis.Axes')
        ax = varargin{1};
        varargin(1) = [];
    else
        ax = nan;
    end

    ip = inputParser;
    addOptional(ip, 'lat', [], @(x) isnumeric(x) || iscell(x));
    parse(ip, varargin{:});
    lat = ip.Results.lat;

    if iscell(lat)
        lat = cell2mat(lat);
    elseif isempty(lat)

        if isnumeric(ax) && isnan(ax)
            lat = yticks;
        else
            lat = yticks(ax);
        end

    end

    if isnumeric(ax) && isnan(ax)
        yticks(lat)
    else
        yticks(ax, lat)
    end

    if isscalar(lat)
        latL = formatlattick(lat, nan);
    elseif isnumeric(lat) || iscell(lat)

        if iscell(lat)
            lat = cell2mat(lat);
        end

        minDiff = min(diff(lat));

        if minDiff >= 1
            sigNum = 0;
        else
            sigNum = ceil(-log10(minDiff));
        end

        latL = arrayfun(@(x) formatlattick(x, sigNum), lat, 'UniformOutput', false);
    else
        error('Invalid input type %s', class(lat));
    end

    if nargout > 0
        varargout = {latL};
        return
    end

    clear varargout

    if isnumeric(ax) && isnan(ax)
        yticklabels(latL)
    else
        yticklabels(ax, latL)
    end

end

%% Subfunctions
function latL = formatlattick(lat, sigNum)
    sgn = sign(lat);

    if ~isnan(sigNum)
        lat = sprintf(['%0.', num2str(sigNum), 'f'], abs(lat));
    end

    latL = num2str(lat);

    if sgn > 0
        latL = [latL, '°N'];
    elseif sgn < 0
        latL = [latL, '°S'];
    else
        latL = '0°';
    end

end
