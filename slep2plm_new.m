%% SLEP2PLM_NEW - Reconstructs spherical harmonic coefficients from a Slepian basis.
%
% Syntax
%   slep2plm_new('demo')
%       Runs a demo for the Slepian to spherical harmonic expansion.
%   [plm, V, N] = slep2plm_new(falpha, r, L, phi, theta, omega)
%       Finds the expansion coefficients of the Slepian basis of a polar
%       cap into the spherical harmonics.
%   [plm, V, N] = slep2plm_new(falpha, region, L)
%       Finds the expansion coefficients of the Slepian basis of a
%       geographical region into the spherical harmonics.
%   [plm, V, N] = slep2plm_new(__, 'Truncation', truncation)
%       Finds the expansion with the specified number of Slepian functions
%       to use.
%   [__, MTAP, truncation] = slep2plm_new(__)
%
% Input arguments
%   falpha - Slepian expansion coefficients
%   r - Radius of the concentration region in degrees
%       The default value is 30 degrees
%   region - Concentration region for the Slepian basis.
%       Supply a boundary-function name, a ulmo.GeoRegion object, a cell
%       of constructor arguments (including {name, buffer}), or an N-by-2
%       outline with columns [longitude, latitude] in degrees.
%       Alternatively, pass the concentration region by name using region=value.
%   L - Bandwidth of the window
%       The default is sqrt(length(falpha)) - 1.
%   phi, theta, omega - Longitude, colatitude, and anticlockwise azimuthal
%       rotation of the centre of the tapers in degrees
%       The default values are 0.
%   truncation - The number of Slepian functions to use in the expansion
%       The default value is the Shannon number N.
%   BeQuiet (name-value) - Whether to suppress basis computation messages from ulmo.slepian.glmalpha.
%       Default flag: true.
%
% Output arguments
%   plm - Standard-type real spherical harmonic expansion coefficients
%   V - All concentration eigenvalues in decreasing order.
%   N - Shannon number of the full basis.
%   MTAP - Original signed order of each cap mode, empty for geographical regions.
%   truncation - The number of Slepian functions used in the expansion
%       The default value is round(N).
%
% Examples
%   Reconstruct and plot a field concentrated in the North Pacific.
%   >>  slep2plm_new('demo')
%
% See also
%   ulmo.slepian.glmalpha, PLM2SLEP_NEW, SLEP2XYZ
%
% Last modified by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)
%   2023/10/21, FJ Simons (fjsimons@alum.mit.edu)

function varargout = slep2plm_new(varargin)
    %% Initialisation
    % Add path to the auxiliary functions
    addpath(fullfile(fileparts(mfilename('fullpath')), 'demos'));

    % Demos
    if ischar(varargin{1}) || isstring(varargin{1})
        demoId = varargin{1};

        if ~strcmpi(demoId, 'demo')
            error('Unknown demo name ''%s''', demoId);
        end

        slep2plm_demo(mfilename);
        return
    end

    % Parse inputs
    [falpha, region, L, phi, theta, omega, truncation, beQuiet] = ...
        parseinputs(varargin{:});

    %% Computing the projection
    lowPassCap = isnumeric(region) && isscalar(region) && isscalar(L);
    rotated = phi ~= 0 || theta ~= 0 || omega ~= 0;
    rotateSelected = rotated && lowPassCap && (isempty(truncation) || truncation < (L + 1) ^ 2);
    if ~rotated || rotateSelected
        % Only a reconstruction without diagnostics can read a partial basis.
        J = "all";
        if rotateSelected && nargout <= 1 && (isempty(truncation) || truncation > 0)
            J = conddefval(truncation, "Shannon");
        end
        [G, V, ~, ~, N, ~, MTAP] = ulmo.slepian.glmalpha(region, L, Truncation = J, BeQuiet = beQuiet);
    else
        % Reuse full rotations and preserve the band-pass SDWCAP modes
        [G, V, ~, ~, N, ~, MTAP] = glmalphapto(region, L, phi, theta, omega);
        idxs = ulmo.slepian.selectSlepianModes(V, numel(V));
        G = G(:, idxs);
        V = V(idxs);
        MTAP = MTAP(idxs);
    end

    truncation = conddefval(truncation, round(N));
    if rotateSelected
        G = ulmo.slepian.rotateGp(G(:, 1:truncation), [omega, -theta, -phi]);
    end

    %% Expansion
    % Get the mapping from LMCOSI into not-block-sorted GLMALPHA
    [~, ~, ~, plm, ~, ~, ~, ~, ~, ronm] = addmon(L);

    % Perform the expansion of the signal into the Slepian basis
    % and stick these coefficients in at the right places

    if isvector(falpha)
        falpha = falpha(:);
        plm(2 * size(plm, 1) + ronm(1:(L + 1) ^ 2)) = ...
            G(:, 1:truncation) * falpha(1:truncation);
    elseif ismatrix(falpha)
        plm = repmat(plm, [1, 1, size(falpha, 1)]);
        id2 = 2 * size(plm, 1) + ronm(1:(L + 1) ^ 2);
        id3 = repmat(id2, [1, size(falpha, 1)]) + ...
            (0:size(falpha, 1) - 1) * size(plm, 1) * size(plm, 2);
        plm(id3) = ...
            G(:, 1:truncation) * falpha(:, 1:truncation)';
    end

    % plm = coef2lmcosi(G(:, 1:truncation) * falpha(1:truncation));

    %% Collecting output
    varargout = {plm, V, N, MTAP, truncation};

    if nargout > 0
        return
    end

    % Plot the function
    plotmesh(plm)
end

%% Subfunctions
function varargout = parseinputs(varargin)
    defaultRegion = 30;
    phiD = 0;
    thetaD = 0;
    omegaD = 0;

    p = inputParser;
    addRequired(p, 'falpha', @isnumeric);
    addOptional(p, 'region', defaultRegion, ...
        @(x) isnumeric(x) || iscell(x) || isa(x, 'ulmo.region.GeoRegion') || isempty(x) || ...
        ((ischar(x) || isStringScalar(x)) && ~any(strcmpi(x, p.Parameters))));
    addOptional(p, 'L', [], @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'phi', phiD, @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'theta', thetaD, @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'omega', omegaD, @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'Truncation', [], @(x) isnumeric(x) || isempty(x));

    addParameter(p, 'BeQuiet', true, @(x) (islogical(x) || isnumeric(x)) && isscalar(x));
    parse(p, varargin{:});
    falpha = p.Results.falpha;

    region = conddefval(p.Results.region, defaultRegion);
    L = p.Results.L;
    phi = conddefval(p.Results.phi, phiD);
    theta = conddefval(p.Results.theta, thetaD);
    omega = conddefval(p.Results.omega, omegaD);

    truncation = round(p.Results.Truncation);

    ulmo.region.mustBeRegionSpec(region, AcceptCapRadius=true, AcceptLonLat=true, AcceptConstructorCell=true);
    region = ulmo.region.resolveRegionSpec(region);

    L = conddefval(L, sqrt(length(falpha)) - 1);

    varargout = {falpha, region, L, phi, theta, omega, truncation, p.Results.BeQuiet};
end

function plotmesh(lmcosi)
    meshSize = 1;
    [mesh, lon, lat] = plm2xyz(lmcosi, meshSize, "BeQuiet", true);
    [cLim, cStep] = optimalclim(mesh, 'Percentile', 0);

    figure(999)
    set(gcf, "NumberTitle", 'off', "Name", ...
        sprintf('%s', upper(mfilename)))
    clf

    [~, cLevels] = loadcbar(cLim, cStep, ...
        "Title", 'Value of the function', ...
        "Colormap", 'temperature anomaly');

    hold on
    contourf(lon, lat, mesh, cLevels, "LineStyle", 'none');
    hold off

    ulmo.plot.formatlonticks()
    ulmo.plot.formatlatticks()
end
