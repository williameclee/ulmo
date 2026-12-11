%% SLEP2XYZ - Reconstructs a longitude–latitude grid from Slepian coefficients.
%
% Syntax
%   [mesh, lon, lat] = slep2xyz(falpha, region, L)
%   [mesh, lon, lat] = slep2xyz(falpha, region, L, meshSize)
%   [mesh, lon, lat] = slep2xyz(falpha, region, L, meshSize, truncation)
%   [mesh, lon, lat, V, N] = slep2xyz(__)
%   slep2xyz('demo')
%
% Input arguments
%   falpha - Slepian expansion coefficients
%   region - Concentration region for the Slepian basis.
%       Supply a boundary-function name, a ulmo.GeoRegion object, a cell
%       of constructor arguments (including {name, buffer}), or an N-by-2
%       outline with columns [longitude, latitude] in degrees. A scalar
%       specifies a north-polar cap radius in degrees.
%   L - Maximum harmonic degree used to construct the Slepian basis.
%       Supply L explicitly for each reconstruction.
%   meshSize - The size of the mesh
%       The default value is 1.
%   truncation - The number of Slepian functions to use in the expansion
%       The default value is the Shannon number N.
%
% Output arguments
%   mesh - The 2D mesh on the sphere
%   lon, lat - The longitude and latitude of the mesh
%       The latitude is ordered from north to south
%   V - Eigenvalues of the Slepian functions
%   N - Shannon number
%
% Examples
%   The following example demonstrate the use of SLEP2XYZ (SLEP2PLM + PLM2XYZ):
%   >>  slep2xyz('demo')
%
% Notes
%   The function is essentially a wrapper for SLEP2PLM and PLM2XYZ.
%
% See also
%   PLM2SLEP_NEW, SLEP2PLM_NEW, PLM2XYZ
%
% Last modified by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)
%   2026/12/10, williameclee@arizona.edu (@williameclee)

function varargout = slep2xyz(slep, region, varargin)
    %% Initialisation
    % Demos
    if ischar(slep) || isstring(slep)
        demoId = slep;

        if ~strcmpi(demoId, 'demo')
            error('Unknown demo name ''%s''', demoId);
        end

        slep2plm_demo(mfilename);
        return
    end

    % Parsing inputs
    [slep, region, L, lp, meshSize, truncation, gaussianSize, beQuiet] = ...
        parseinputs(slep, region, varargin{:});

    %% Computing the mesh
    [lmcosi, V, N] = slep2plm_new(slep, region, L, "Truncation", truncation);
    lmcosi = lmcosi(lmcosi(:, 1) <= lp, :);

    if gaussianSize > 0
        lmcosi = sphgaussfilt(lmcosi, gaussianSize);
    end

    [mesh, lon, lat] = plm2xyz(lmcosi, meshSize, "BeQuiet", beQuiet);

    %% Collecting output
    varargout = {mesh, lon, lat, V, N};
end

%% Subfunctions
function varargout = parseinputs(varargin)
    p = inputParser;
    addRequired(p, 'SlepianCoefficient', @isnumeric);
    addRequired(p, 'region', ...
        @(x) ischar(x) || isStringScalar(x) || iscell(x) || isa(x, "ulmo.region.GeoRegion") || ...
        isnumeric(x));
    addOptional(p, 'L', [], @isnumeric);
    addOptional(p, 'MeshSize', 1, @isnumeric);
    addOptional(p, 'Truncation', [], @isnumeric);
    addOptional(p, 'LowPass', [], @isnumeric);
    addParameter(p, 'Gaussian', 0, @isnumeric);
    addParameter(p, 'BeQuiet', false, @islogical);
    parse(p, varargin{:});
    slep = p.Results.SlepianCoefficient;
    region = p.Results.region;
    L = p.Results.L;
    if isempty(L)
        error('ULMO:slep2xyz:MissingDegree', ...
            'Supply the maximum harmonic degree L used to construct the Slepian basis.');
    end
    meshSize = p.Results.MeshSize;
    truncation = p.Results.Truncation;
    gaussianSize = p.Results.Gaussian;
    beQuiet = p.Results.BeQuiet;
    lp = p.Results.LowPass;

    if isempty(lp) || isnan(lp)
        lp = L;
    end

    % Check if L is valid
    Ldata = sqrt(length(slep)) - 1;
    if floor(Ldata) ~= L
        error('Invalid input size')
    end

    if L > Ldata
        warning('L is larger than the data supports. Setting L to %d.', Ldata);
    end

    L = min(L, Ldata);

    varargout = {slep, region, L, lp, meshSize, truncation, gaussianSize, beQuiet};
end
