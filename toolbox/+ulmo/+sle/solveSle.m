%% SOLVESLE - Solves the elastic sea-level equation for a fixed ocean region.
% Computes the relative sea-level load and barystatic sea level from
% spherical harmonic forcing, with optional formal uncertainty propagation.
%
% Syntax
%   rslSd = ulmo.sle.solveSle(forcing)
%   [rslSd, rslSdStd, gmsl, gmslStd] = ulmo.sle.solveSle(forcing, forcingStd, L, ocean)
%   [rslSd, rslSdStd, gmsl, gmslStd] = ulmo.sle.solveSle(forcing, [], L, ocean)
%   rslSd = ulmo.sle.solveSle(__, "Name", value)
%
% Input arguments
%   forcing - Surface mass density spherical harmonic coefficients.
%       Forcing is not additionally localised; any ocean signal is retained.
%       M = addmup(L). A single epoch may be 2-D.
%       Size: (M, 4, N) in lmcosi order or (M, 2, N) in cosi order.
%       Unit: kg/m^2, equivalent to mm of fresh water.
%   forcingStd (optional) - Formal standard deviations of forcing.
%       An empty value disables uncertainty propagation.
%       Size: same as forcing.
%       Unit: same as forcing for coefficient columns.
%       Default field: [].
%   L (optional) - SLE bandwidth.
%       Default bandwidth: inferred from forcing.
%   ocean (optional) - Ocean domain.
%       Accepts a ulmo.GeoRegion or a longitude/latitude polygon.
%       Size: (n, 2) for a polygon.
%       Unit: degrees for polygon coordinates.
%       Default domain: ulmo.GeoRegion('alloceans', "Buffer", 0.5).
%   Frame (name-value) - Reference frame.
%       'CF': centre of figure; 'CM': centre of mass.
%       Default frame: 'CF'.
%   LoveNumSource (name-value) - Source of the Love numbers.
%       Options: 'ISSM' or 'ALMA3 <model>'. The 'Wahr' set lacks the
%       required Love numbers.
%       Default source: 'ISSM'.
%   RotationFeedback (name-value) - Whether to include rotation feedback.
%       Default option: true.
%   RelativeTolerance (name-value) - Relative residual of each linear solve.
%       Default tolerance: 1e-12.
%   Tolerance (name-value) - Positive absolute ocean mass residual tolerance.
%       Unit: m.
%       Default tolerance: 1e-9.
%   MaxIter (name-value) - Maximum iterations.
%       Default iteration limit: 100.
%   OceanKernel (name-value) - Precomputed ocean-localisation matrix.
%       Must match the ocean geometry, bandwidth L and KernelOrder.
%       The first column gives the ocean function; entry (1,1) gives
%       the positive ocean area fraction used for mass conservation.
%       An empty value computes or loads the kernel.
%       Size: ((L+1)^2, (L+1)^2).
%       Default kernel: [].
%   OceanFunction (name-value) - Legacy ocean function; accepted but unused.
%       OceanKernel supplies the geometry.
%       Default function: [].
%   KernelOrder (name-value) - Indices mapping cosi to kernel order.
%       An empty value uses KERNELORDER(L).
%       Size: vector with (L+1)^2 elements.
%       Default order: [].
%   BeQuiet (name-value) - Whether to suppress the progress waitbar.
%       Default option: false.
%
% Output arguments
%   rslSd - Relative sea-level load coefficients, physical over the ocean.
%       Matches the input column layout. A single epoch is a 2-D matrix.
%       Size: (addmup(L), 4, N) or (addmup(L), 2, N).
%       Unit: kg/m^2 for coefficient columns, equivalent to mm of fresh water.
%   rslSdStd - Formal standard deviations of rslSd.
%       Empty when forcingStd is not supplied.
%       Size: same as rslSd.
%       Unit: same as rslSd for coefficient columns.
%   gmsl - Barystatic sea level over the specified ocean domain.
%       Size: (N, 1).
%       Unit: mm.
%   gmslStd - Formal standard deviation of gmsl.
%       Empty when forcingStd is not supplied.
%       Size: (N, 1).
%       Unit: mm.
%
% Notes
%   The mass-density SLE and its linear solve are
%       S = KS * S + KF * F,
%   where:
%     - KS: RSL load's response kernel to itself (not explicitly constructed)
%     - KF: RSL load's response kernel to forcing (forcKer)
%     - S: Globally extended RSL load coefficients (rslSdPlms)
%
%   Mass conservation and barystatic sea level satisfy
%       e00^T * O * S + e00^T * F = 0,
%       gmsl = 1e3 * (e00^T * O * S) / (rhoW * O00).
%   The mass residual is checked in metres against Tolerance (tol).
%
%   Independent forcing variances propagate through the complete response:
%       T = A \ KF,
%       V[S] = (T.^2) * V[F],
%       V[gmsl] = (1e3 / (rhoW * O00))^2 * V[F00].
%   where:
%     - T: Full forcing-to-RSL response, computed in blocks
%     - V[F]: Forcing variances (forcSdStdPlms.^2)
%     - V[S]: RSL load variances
%
%   The ocean function is fixed. Its domain should include the polar oceans
%   for global mass balance.
%   Linear uncertainties assume independent input errors but retain all
%   correlations induced by the response and mass constraint.
%   Response columns are computed in blocks to bound memory.
%
% References
%   Adhikari, S et al. (2016). ISSM-SESAW v1.0: mesh-based computation
%       of gravitationally consistent sea-level and geodetic signatures caused
%       by cryosphere and climate driven mass change. Geoscientific Model
%       Development, 9(3):1087-1109. doi: 10.5194/gmd-9-1087-2016.
%   Adhikari, S et al. (2019). Sea-level fingerprints emergent from GRACE
%       mission data. Earth System Science Data, 11(2):629-646.
%       doi: 10.5194/essd-11-629-2019.
%
% See also
%   GRACE2FINGERPRINT, ulmo.sle.solveDegree1, ulmo.slepian.kernelcp, KERNELORDER, LOVENUMBER
%
% Created by
%   2024/11/20, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function varargout = solveSle(varargin)
    %% Initialisation
    % Load all missing variables and convert to correct formats

    % Parse input arguments
    [forcSdPlm, forcSdStdPlm, inclDO, doError, ...
         L, ocean, frame, loveNumSrc, doRotation, maxIter, ...
         ocnKer, kerOrder, beQuiet, tol, solverTol] = ...
        parseinputs(varargin{:});

    % Create progress bar
    if ~beQuiet
        wbar = waitbar(0, 'Initialising', "Name", upper(mfilename));
        cleanup = onCleanup(@() deleteWaitbar(wbar));
    end

    %% Data preparation
    % Load the ocean kernel if not provided
    if isempty(ocnKer)

        if ~beQuiet
            waitbar(0, wbar, 'Computing ocean kernel');
        end

        ocnKer = ulmo.slepian.kernelcp(L, ocean, "BeQuiet", true);
    end

    % Multiplying a constant field by the ocean mask gives this column.
    % Use the same geometry for localization, mass balance and ocean area.
    ocnFunPlms = ocnKer(:, 1);
    ocnArea = ocnFunPlms(1);

    if ~isfinite(ocnArea) || ocnArea <= 0
        error('ULMO:solvesle:InvalidOceanArea', ...
        'OceanKernel must have a finite, positive ocean area in (1,1).');
    end

    % Load the permutation order from cosi -> flat
    if isempty(kerOrder)
        kerOrder = kernelorder(L);
    end

    kerOrder = kerOrder(:);

    % Flatten the SH arrays to 2D
    forcSdPlm = ensureplmdegree(forcSdPlm, L, 'traditional');
    forcSdStdPlm = ensureplmdegree(forcSdStdPlm, L, 'traditional');

    forcSdPlm = reshape(forcSdPlm, [], size(forcSdPlm, 3));
    forcSdStdPlm = reshape(forcSdStdPlm, [], size(forcSdStdPlm, 3));
    forcSdPlms = forcSdPlm(kerOrder, :);
    forcSdStdPlms = forcSdStdPlm(kerOrder, :);

    %% Kernel preparation
    % Prepare G+R and KF for the mass-density SLE.

    if ~beQuiet
        waitbar(0, wbar, 'Constructing SLE kernel');
    end

    [earthRespKer, forcKer, waterDen] = prepareSleKernels( ...
        L, ocnKer, Frame = frame, ...
        LoveNumSource = loveNumSrc, RotationFeedback = doRotation, ...
        KernelOrder = kerOrder);

    if any(~isfinite(forcSdPlms), 'all') || any(~isfinite(forcSdStdPlms), 'all')
        error('ULMO:solvesle:NonFiniteIterate', 'Forcing and errors must be finite.');
    end

    %% SLE solution
    % Solve A * S = KF * F for all epochs
    rslSdPlms = solveSleSystem(ocnKer, earthRespKer, forcKer * forcSdPlms, ...
        RelativeTolerance = solverTol, MaxIter = maxIter);
    % Convert S to metres, then apply O for the ocean mass check
    rslPlms = rslSdPlms / waterDen;
    rslOcnPlms = ocnKer * rslPlms;
    % Tolerance remains an absolute physical residual check, in metres
    if max(abs(rslOcnPlms(1, :) + forcSdPlms(1, :) / waterDen), [], 'all') > tol
        error('ULMO:solvesle:NonConvergence', ...
            ['The ocean mass residual (%.5g) exceeds tolerance (%.5g); ', ...
         'the relative tolerance (%.5g) in the kernel solver is likely too high.'], ...
            max(abs(rslOcnPlms(1, :) + forcSdPlms(1, :) / waterDen), [], 'all'), tol, solverTol);
    end

    %% Variance propagation
    if doError
        rslSdStdPlms = sqrt(propagateSleVariance(ocnKer, earthRespKer, forcKer, forcSdStdPlms .^ 2, ...
            RelativeTolerance = solverTol, MaxIter = maxIter));
        % Mass conservation gives sigma[(O*S)00] = sigma[F00].
        gmslStd = abs(forcSdStdPlms(1, :)) / ocnArea / waterDen * 1e3; % kg/m^2 -> mm
    end

    %% Post-processing
    if ~beQuiet
        waitbar(1, wbar, 'Post-processing results');
    end

    rslSdPlms = rslPlms * waterDen;
    % Ocean C00 divided by O00 gives the ocean mean.
    gmsl = rslOcnPlms(1, :) ./ ocnFunPlms(1, :) * 1e3; % m -> mm (= kg/m^2)

    if isvector(rslSdPlms)
        rslSdPlm = zeros([addmup(L), 2]);
        rslSdPlm(kerOrder) = rslSdPlms;
    else
        rslSdPlm = zeros([addmup(L) * 2, size(rslSdPlms, 2)]);
        rslSdPlm(kerOrder, :) = rslSdPlms;
        rslSdPlm = ...
            reshape(rslSdPlm, [addmup(L), 2, size(rslSdPlms, 2)]);
    end

    if inclDO
        [order, degree] = addmon(L);

        if isvector(rslSdPlms)
            rslSdPlm = [degree, order, rslSdPlm];
        else
            degree = repmat(degree, [1, 1, size(rslSdPlm, 3)]);
            order = repmat(order, [1, 1, size(rslSdPlm, 3)]);
            rslSdPlm = cat(2, degree, order, rslSdPlm);
        end

    end

    if ~doError
        varargout = {rslSdPlm, [], gmsl(:), []};
        return
    end

    if isvector(rslSdStdPlms)
        rslSdStdPlm = zeros([addmup(L), 2]);
        rslSdStdPlm(kerOrder) = rslSdStdPlms;
    else
        rslSdStdPlm = zeros([addmup(L) * 2, size(rslSdStdPlms, 2)]);
        rslSdStdPlm(kerOrder, :) = rslSdStdPlms;
        rslSdStdPlm = reshape(rslSdStdPlm, [addmup(L), 2, size(rslSdStdPlms, 2)]);
    end

    if inclDO

        if isvector(rslSdStdPlms)
            rslSdStdPlm = [degree, order, rslSdStdPlm];
        else
            rslSdStdPlm = cat(2, degree, order, rslSdStdPlm);
        end

    end

    varargout = {rslSdPlm, rslSdStdPlm, gmsl(:), gmslStd(:)};
end

%% Subfunctions
% Parse input arguments
function varargout = parseinputs(varargin)
    ip = inputParser;
    addRequired(ip, 'ForcingPlm', ...
        @(x) isnumeric(x));
    addOptional(ip, 'ForcingStdPlm', [], ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'L', [], ...
        @(x) (isnumeric(x) && isscalar(x) && x > 0) || isempty(x));
    addOptional(ip, 'Ocean', ulmo.GeoRegion('alloceans', "Buffer", 0.5), ...
        @(x) isa(x, 'ulmo.region.GeoRegion') || (isnumeric(x) && ismatrix(x) && size(x, 2) == 2));
    addOptional(ip, 'frame', 'CF', ...
        @(x) ischar(validatestring(upper(x), {'CM', 'CF'})));
    addOptional(ip, 'RotationFeedback', true, ...
        @(x) islogical(x) || isnumeric(x));
    addOptional(ip, 'maxIter', 100, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 1 && x == fix(x));
    addParameter(ip, 'Tolerance', 1e-9, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x >= 0);
    addParameter(ip, 'RelativeTolerance', 1e-12, ...
        @(x) isnumeric(x) && isscalar(x) && isfinite(x) && x > 0 && x < 1);
    addParameter(ip, 'LoveNumSource', 'ISSM', ...
        @(x) ischar(x) || isstring(x));
    addParameter(ip, 'OceanKernel', [], @(x) isnumeric(x));
    addParameter(ip, 'OceanFunction', [], @(x) isnumeric(x));
    addParameter(ip, 'KernelOrder', [], @(x) isnumeric(x));
    addParameter(ip, 'BeQuiet', false, @(x) (isnumeric(x) || islogical(x)) && isscalar(x));
    parse(ip, varargin{:});
    forcPlm = squeeze(ip.Results.ForcingPlm);
    forcStdPlm = squeeze(ip.Results.ForcingStdPlm);
    L = ip.Results.L;
    ocnDom = ip.Results.Ocean;
    frame = upper(ip.Results.frame);
    loveNumSrc = char(ip.Results.LoveNumSource);
    doRotation = ip.Results.RotationFeedback;
    maxIter = ip.Results.maxIter;
    ocnKernel = ip.Results.OceanKernel;
    kernelOrder = ip.Results.KernelOrder;
    beQuiet = logical(ip.Results.BeQuiet);

    if strcmpi(loveNumSrc, "Wahr")
        error(['Wahr''s (and slepian''s) love numbers are only provided for loading gravitational potential, which would not be sufficient for solving the SLE. ', ...
               'Consider using ISSM (preferred) or ALMA3 love numbers instead.']);
    end

    if ip.Results.Tolerance == 0
        error('ULMO:solvesle:InvalidTolerance', 'Tolerance must be positive.');
    end

    % Check input sizes
    inclDO = size(forcPlm, 2) == 4;

    if isempty(forcStdPlm)
        forcStdPlm = zeros(size(forcPlm));
        doError = false;
    else

        if ~isequal(size(forcStdPlm), size(forcPlm))
            error('ULMO:solvesle:InvalidInput:InputSizeNotMatch', ...
                'Input size of FORCINGSTDPLM ([%s]) does not match FORCINGPLM ([%s])', ...
                strjoin(string(size(forcStdPlm)), ', '), ...
                strjoin(string(size(forcPlm)), ', '));
        end

        doError = true;

    end

    % Find the degree of the spherical harmonic coefficients
    if inclDO

        if isempty(L)
            L = max(forcPlm(:, 1, 1));
        end

        forcPlm = forcPlm(:, 3:4, :);
        forcStdPlm = forcStdPlm(:, 3:4, :);

    elseif isempty(L)
        L = finddegree(forcPlm(:, :, 1));
    end

    varargout = ...
        {forcPlm, forcStdPlm, inclDO, doError, ...
         L, ocnDom, frame, loveNumSrc, doRotation, maxIter, ...
         ocnKernel, kernelOrder, beQuiet, ip.Results.Tolerance, ip.Results.RelativeTolerance};
end

% Find the degree of the spherical harmonic coefficients based on the
% number of terms
function L = finddegree(Plm)
    terms = size(Plm, 1);
    syms x y
    eq = x ^ 2 + 3 * x + (2 - 2 * y) == 0;
    eq = subs(eq, y, terms);
    Ls = solve(eq, x);
    L = Ls(Ls > 0);
end
