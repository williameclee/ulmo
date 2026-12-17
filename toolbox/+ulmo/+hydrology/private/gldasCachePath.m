%% GLDASCACHEPATH - Builds the path for GLDAS grids or spherical harmonic coefficients.
% Both representations use the same time configuration. Only grids can be
% resampled in space. A maximum degree of zero selects a harmonic file.

function [path, hasBounds] = gldasCachePath(product, component, timeStep, interpolation, options)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct
    component (1, 1) string
    timeStep
    interpolation (1, 1) string
    options.MeshSize = []
    options.LonOrigin = []
    options.Lmax = []
end

[~, ~, useMean, timeConfig] = normalisetimeconfig(timeStep, interpolation);
if strcmp(timeConfig, 'midmonth')
    timeConfig = 'native';
end
hasBounds = useMean || strcmp(timeConfig, 'native');

folder = fullfile(getenv('IFILES'), 'GLDAS', char(product));
stem = sprintf('%s-%s-%s', char(product), component, timeConfig);
if ~isempty(options.Lmax)
    folder = fullfile(folder, 'SphericalHarmonics');
    stem = sprintf('%s-L%d', stem, options.Lmax);
elseif ~isempty(options.MeshSize)
    stem = sprintf('%s-H%.17gO%.17g', stem, options.MeshSize, options.LonOrigin);
end
path = fullfile(folder, [stem, '.nc']);
end
