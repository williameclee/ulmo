%% PLM2SLEP_NEW - Projects spherical harmonic coefficients onto a Slepian basis.
%
% Syntax
%   plm2slep_new(demoId)
%       Runs a demo with the specified name.
%   [falpha, V, N] = plm2slep_new(Plm, r, L, phi, theta, omega)
%       Finds the expansion coefficients of the function into the Slepian
%       basis of a polar cap.
%   [falpha, V, N] = plm2slep_new(Plm, region, L)
%       Finds the expansion coefficients of the function into the Slepian
%       basis of a geographical region.
%   [falpha, V, N] = plm2slep_new(__, nosort, J)
%       Finds the expansion with the specified sorting and the number of
%       eigenfunctions to use.
%   [__, MTAP, G] = plm2slep_new(__)
%
% Input arguments
%   Plm - Standard-type real spherical harmonic expansion coefficients
%   r - Radius of the concentration region in degrees
%       Alternatively, phi, theta and omega can also be specified following
%       r.
%       The default value is 30 degrees.
%       Format: scalar or four-element vector [r, phi, theta, omega].
%   region - Concentration region for the Slepian basis.
%       Supply a boundary-function name, a ulmo.GeoRegion object, a cell
%       of constructor arguments (including {name, buffer}), or an N-by-2
%       outline with columns [longitude, latitude] in degrees.
%       Alternatively, pass the concentration region by name using region=value.
%   MoreRegionSpecs - Additional constructor options for a named region.
%       Default options: {}.
%   L - Bandwidth of the window
%       The default value is 18.
%   phi, theta, omega - Longitude, colatitude, and anticlockwise azimuthal
%       rotation of the centre of the tapers in degrees
%       The default values are 0.
%   NoSort - Whether to keep computed cap modes in signed-order groups.
%       Use true only with "all" or the full numeric count.
%       Geographical and supplied bases keep their original order.
%       Default flag: false.
%   J - Number of leading modes to retain.
%       Specify a positive integer, "all" or "Shannon". The latter rounds
%       the full Shannon number and retains at least one mode.
%       Default selection: "all".
%   GVN (name-value) - Supplied basis {G, V, N}. Retain the first requested
%       columns in their supplied order and preserve their signs. An excessive
%       count issues a warning and retains all supplied columns.
%
% Output arguments
%   falpha - Expansion coefficients of the function into the Slepian
%       basis
%   V - Eigenvalues of the Slepian functions in question
%   N - Shannon number of the full basis
%   MTAP - Orders of the Slepian functions in question, if preserved
%   G - Matrix with the spherical harmonic expansion
%            coefficients of the Slepian functions used
%
% Examples
%   Project a degree-one field onto a basis concentrated in the Gulf.
%   >>  plm = [0 0 1 0; 1 0 0.3 0; 1 1 0.1 -0.2];
%   >>  c = plm2slep_new(plm, region="gulf", L=1);
%
% See also
%   ulmo.slepian.glmalpha, SLEP2PLM_NEW
%
% Last modified by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)
%   2023/09/26, FJ Simons (fjsimons@alum.mit.edu)
%   2013/04/24, Chris Harig (charig@princeton.edu)

function varargout = plm2slep_new(varargin)
    %% Initialisation
    % Demos
    if ischar(varargin{1}) || isstring(varargin{1})
        demoId = varargin{1};

        switch demoId
            case 'demo1'
                plm2slep_demo1
            case 'demo2'
                plm2slep_demo2
            case 'demo3'
                plm2slep_demo3
            otherwise
                error('Unknown demo ''%s''', upper(demoId))
        end

        return
    end

    % Parse inputs
    [lmcosi, region, L, phi, theta, omega, nosort, J, beQuiet, GVN, fmt, isError, callChain] = ...
        parseinputs(varargin{:});

    maxL = max(L);
    lowPassCap = isnumeric(region) && isscalar(region) && isscalar(L);
    rotated = phi ~= 0 || theta ~= 0 || omega ~= 0;
    partial = strcmpi(J, "Shannon") || (isnumeric(J) && J < (maxL + 1) ^ 2);

    %% Select the projection basis
    if ~isempty(GVN)
        mustBeGVN(GVN, maxL);
        [G, V, N] = GVN{:};
        J = ulmo.slepian.resolveSlepianModeCount(J, size(G, 2), N, SuppliedBasis = true);
        if J < size(G, 2)
            G = G(:, 1:J);
            V = V(1:J);
        end
        MTAP = NaN;
    elseif ~rotated || (lowPassCap && partial && ~nosort)
        [G, V, ~, ~, N, ~, MTAP] = ulmo.slepian.glmalpha(region, L, Truncation = J, ...
            SortByConcentration = ~nosort, BeQuiet = beQuiet, CallChain = callChain);
        if rotated
            % PTOSLEP applies these angles to each low-pass mode independently
            G = ulmo.slepian.rotateGp(G, [omega, -theta, -phi]);
        end
    else
        % Reuse full rotations. Band-pass SDWCAP modes can differ in sign and order
        available = (maxL + 1) ^ 2;
        if ~isscalar(L)
            available = available - L(1) ^ 2;
        end
        useShannon = strcmpi(J, "Shannon");
        if ~useShannon
            J = ulmo.slepian.resolveSlepianModeCount(J, available);
        end
        assert(~nosort || (~useShannon && J == available), ...
            'ULMO:plm2slep:UnsortedCapTruncation', ...
            'With NoSort=true, request all %d cap modes.', available);
        [G, V, ~, ~, N, ~, MTAP] = glmalphapto(region, L, phi, theta, omega);
        if useShannon
            J = ulmo.slepian.resolveSlepianModeCount(J, available, N);
        end
        if ~nosort
            idxs = ulmo.slepian.selectSlepianModes(V, J);
            G = G(:, idxs);
            V = V(idxs);
            MTAP = MTAP(idxs);
        end
    end

    % Match the harmonic coefficients to the rows of G.
    [~, ~, ~, ~, ~, ~, ~, ~, ~, ronm] = addmon(maxL);

    % Make sure that the requested L acts as truncation on lmcosi
    % or if we don't have enough, pad with zeros
    if ismatrix(lmcosi)

        if size(lmcosi, 2) == 4
            lmcosi = lmcosi(:, 3:4);
        end

        if size(lmcosi, 1) < addmup(maxL)
            % The lm part is not used anyway
            lmcosi(addmup(maxL), 1, :) = 0;
        elseif size(lmcosi, 1) > addmup(maxL)
            lmcosi = lmcosi(1:addmup(maxL), :);
        end

        % Perform the expansion of the signal into the Slepian basis
        falpha = G' * lmcosi(ronm(1:(maxL + 1) ^ 2));

    elseif ndims(lmcosi) == 3

        if strcmp(fmt, 'timefirst')
            lmcosi = permute(lmcosi, [2, 3, 1]);
        end

        if size(lmcosi, 2) == 4
            lmcosi = lmcosi(:, 3:4, :);
        end

        if size(lmcosi, 1) < addmup(maxL)
            % The lm part is not used anyway
            lmcosi(addmup(maxL), 1, :) = 0;
        else
            lmcosi = lmcosi(1:addmup(maxL), :, :);
        end

        lmcosi = reshape(lmcosi, ...
            [size(lmcosi, 1) * size(lmcosi, 2), size(lmcosi, 3)]);

        % Perform the expansion of the signal into the Slepian basis
        if ~isError
            falpha = G' * lmcosi(ronm(1:(maxL + 1) ^ 2), :);
        else
            falpha = sqrt((G .^ 2)' * lmcosi(ronm(1:(maxL + 1) ^ 2), :) .^ 2);
        end

        if strcmp(fmt, 'timefirst')
            falpha = permute(falpha, [2, 1]);
        end

    end

    %% Returning requested outputs
    varargout = {falpha, V, N, MTAP, G};

end

%% Subfunctions
function varargout = parseinputs(varargin)
    dfOpt.region = 30;
    dfOpt.L = 18;
    dfOpt.Phi = 0;
    dfOpt.Theta = 0;
    dfOpt.Omega = 0;
    dfOpt.NoSort = false;
    dfOpt.J = "all";
    dfOpt.Upscale = 0;
    dfOpt.Format = 'timefirst';
    dfOpt.IsError = false;
    dfOpt.BeQuiet = 0.5;

    ip = inputParser;
    addRequired(ip, 'lmcosi', ...
        @(x) isnumeric(x) || ischar(x));
    addOptional(ip, 'region', dfOpt.region, ...
        @(x) isnumeric(x) || iscell(x) || isa(x, 'ulmo.region.GeoRegion') || isempty(x) || ...
        ((ischar(x) || isStringScalar(x)) && ~any(strcmpi(x, ip.Parameters))));
    addOptional(ip, 'L', dfOpt.L, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'phi', dfOpt.Phi, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'theta', dfOpt.Theta, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'omega', dfOpt.Omega, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'NoSort', dfOpt.NoSort, ...
        @(x) isnumeric(x) || islogical(x) || isempty(x));
    addOptional(ip, 'J', dfOpt.J, @ulmo.slepian.mustBeTruncation);
    addOptional(ip, 'Upscale', dfOpt.Upscale, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'MoreRegionSpecs', {}, @iscell);
    addParameter(ip, 'GVN', {}, @(x) iscell(x) && length(x) == 3);
    addParameter(ip, 'Format', dfOpt.Format, ...
        @(x) ischar(validatestring(x, {'timefirst', 'traditional'})));
    addParameter(ip, 'IsError', dfOpt.IsError, ...
        @(x) (isnumeric(x) || islogical(x)) && isscalar(x));
    addParameter(ip, 'BeQuiet', dfOpt.BeQuiet, ...
        @(x) (isnumeric(x) || islogical(x)) && isscalar(x));
    addParameter(ip, "CallChain", {}, @iscell);
    parse(ip, varargin{:});

    lmcosi = ip.Results.lmcosi;
    region = conddefval(ip.Results.region, dfOpt.region);
    L = conddefval(ip.Results.L, dfOpt.L);
    phi = conddefval(ip.Results.phi, dfOpt.Phi);
    theta = conddefval(ip.Results.theta, dfOpt.Theta);
    omega = conddefval(ip.Results.omega, dfOpt.Omega);
    nosort = conddefval(ip.Results.NoSort, dfOpt.NoSort);
    J = ip.Results.J;
    upscale = conddefval(ip.Results.Upscale, dfOpt.Upscale);
    moreRegionSpecs = ip.Results.MoreRegionSpecs;
    beQuiet = double(conddefval(ip.Results.BeQuiet, dfOpt.BeQuiet)) * 2;
    GVN = ip.Results.GVN;
    fmt = ip.Results.Format;
    isError = logical(ip.Results.IsError);
    callChain = [ip.Results.CallChain, {mfilename}];

    if isnumeric(region) && isvector(region) && ~isscalar(region)

        if numel(region) ~= 4
            error('ULMO:plm2slep:InvalidCap', ...
                'Specify a scalar radius or [radius, longitude, colatitude, azimuth].');
        end

        phi = region(2);
        theta = region(3);
        omega = region(4);
        region = region(1);
    end
    ulmo.region.mustBeRegionSpec(region, AcceptCapRadius=true, AcceptLonLat=true, AcceptConstructorCell=true);
    region = ulmo.region.resolveRegionSpec(region, moreRegionSpecs{:}, DefaultUpscale=upscale);

    varargout = {lmcosi, region, L, phi, theta, omega, nosort, J, beQuiet, GVN, fmt, isError, callChain};
end
