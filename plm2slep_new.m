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
%   NoSort - Logical flag to sort the eigenvalues and eigenfunctions
%       - false: Will sort the output according to the global eigenvalue.
%       - true: Will not sort thus the "block" sorting is preserved,
%       The default value is false (i.e. sort).
%   J - Number of largest eigenfunctions in which to expand
%       The default value is all the (L+1)^2 eigenfunctions (no truncation).
%
% Output arguments
%   falpha - Expansion coefficients of the function into the Slepian
%       basis
%   V - Eigenvalues of the Slepian functions in question
%   N - Shannon number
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
%   GLMALPHA_NEW, SLEP2PLM_NEW
%
% Last modified by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)
%   2026/12/10, williameclee@arizona.edu (@williameclee)
%   2023/09/26, fjsimons@alum.mit.edu (@fjsimons)
%   2013/04/24, charig@princeton.edu (@harig00)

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
    % The spherical harmonic dimension
    if isscalar(L)
        ldim = (L + 1) ^ 2;
    else
        ldim = (L(2) + 1) ^ 2 - L(1) ^ 2;
    end

    J = conddefval(J, ldim);

    %% Computing the projection
    % If it is the standard North-Polar cap or a geographical region, it's easy
    if ~isempty(GVN)
        G = GVN{1};
        V = GVN{2};
        N = GVN{3};
        MTAP = nan;
    elseif phi == 0 && theta == 0 && omega == 0
        % Get the Slepian basis; definitely not block-sorted as for the rotated
        % versions this will make no sense at all anymore
        % Glmalpha can handle a string, cell, or coordinates as TH, so this is ok
        [G, V, ~, ~, N, ~, MTAP, ~] = ...
            glmalpha_new(region, L, "J", J, "BeQuiet", beQuiet, "CallChain", callChain);

    else
        % Need to get a complete GLMALPHA but for the rotated basis
        % Definitely, "single-order" has lost its meaning here, but the MTAP
        % will still identify what the order of the unrotated original was
        [G, V, ~, ~, N, ~, MTAP, ~] = ...
            glmalphapto(region, L, phi, theta, omega);
    end

    if ~nosort
        % Sort by decreasing eigenvalue
        [V, vi] = sort(V, 'descend');
        G = G(:, vi);

        if ~isnan(MTAP)
            MTAP = MTAP(vi);
        end

        % If you don't do this, the eigenfunctions are ordered in the way
        % that they correspond to single-orders back when, unrotated, they
        % belonged to a polar cap, and the eigenvalues are sorted within
        % these blocks. This is useful for, e.g. SPIE2009_1 a la SDSNEEUW.
    end

    % Get the mapping from LMCOSI into not-block-sorted GLMALPHA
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
    dfOpt.Truncation = [];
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
    addOptional(ip, 'J', dfOpt.Truncation, ...
        @(x) isnumeric(x) || isempty(x));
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
    J = conddefval(ip.Results.J, dfOpt.Truncation);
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
