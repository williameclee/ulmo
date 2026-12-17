%% LOCATEGLDASOUTPUTPATH - Builds the path for GLDAS grids or spherical harmonic coefficients.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [path, hasBounds] = locateGldasOutputPath(product, component, timeStep, interpolation, options)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct
    component (1, 1) string
    timeStep
    interpolation (1, 1) string
    options.MeshSize = []
    options.LonOrigin = []
    options.Lmax = []
end

% Noah already supplies monthly means, so both readers share the native label.
if strcmpi(timeStep, 'midmonth')
    timeStep = [];
end
[~, ~, useMean, timeConfig] = normalisetimeconfig(timeStep, interpolation);
hasBounds = isempty(timeStep) || useMean;

folder = fullfile(getenv('IFILES'), 'GLDAS', char(product));
stem = sprintf('%s-%s-%s', char(product), component, timeConfig);
stem = replace(stem, '-Tnative', '');

if ~isempty(options.Lmax)
    folder = fullfile(folder, 'SH');
    stem = sprintf('%s-L%d', stem, options.Lmax);
elseif ~isempty(options.MeshSize)
    stem = sprintf('%s-H%sO%s', stem, num2filename(options.MeshSize), num2filename(options.LonOrigin));
end

path = fullfile(folder, [stem, '.nc']);
end
