%% GRACE2SLEPT_NEW - Takes GRACE data created by GRACE2PLMT and projects onto a Slepian basis.
%
% Syntax
%   [slept, stdSlept, dates] = GRACE2SLEPT_NEW(product, domain, L)
%   [slept, stdSlept, dates] = ...
%       GRACE2SLEPT_NEW(product, domain, L, phi, theta, omega, Truncation=J)
%   [slept, stdSlept, dates] = GRACE2SLEPT_NEW(__, 'Name', Value)
%   [__, domain, G, eigfun, V, N] = GRACE2SLEPT_NEW(__)
%
% Input arguments
%   product (optional) - GRACE source as {centre, release, source degree}.
%       Centres: CSR, GFZ, JPL or CSR mascon.
%       Releases: "RL04", "RL05" or "RL06". RL04 loading is not implemented.
%       Default product: {'CSR', 'RL06', 60}.
%   domain (optional) - Named GeoDomain, domain name or constructor arguments,
%       polar-cap radius in degrees, or an N-by-2 longitude/latitude polygon.
%       Use {name, buffer} for a buffered domain.
%       Default domain: 'greenland'.
%   L (optional) - Maximum degree or pair [Lmin, Lmax] for a band-pass basis.
%       Default bandwidth: 60.
%   phi, theta, omega (optional) - Longitude, colatitude and anticlockwise
%       azimuth of the taper centre, in degrees.
%       Default angles: [0, 0, 0].
%   TimeRange (name-value) - Inclusive pair of datetimes or serial date numbers.
%       Default range: all available dates.
%   MoreRegionSpecs (name-value) - Additional GeoDomain constructor arguments.
%   Truncation (name-value) - Number of retained Slepian modes, or 'N' for
%       the Shannon number. The default retains all modes.
%   Deg1Correction, C20Correction, C30Correction (name-value) - Whether to apply
%       the degree-1, C20 and C30 replacement series, respectively.
%       Default selection: enabled for RL06 and disabled for earlier releases.
%   RecomputeDegree1 (name-value) - Whether to recompute low-degree coefficients.
%       Accepts a logical flag, a GIA model name or a cell of solver arguments.
%       Default option: false.
%   LoveNumSource (name-value) - Load Love numbers for surface mass density.
%       Default source: "ISSM".
%   Unit (name-value) - Coefficient unit, "GRAV", "POT" or "SD".
%       Default unit: "SD".
%   OutputFormat (name-value) - Coefficient layout, "timefirst" or "traditional".
%       Default format: "timefirst".
%   TimeFormat (name-value) - Date representation, "datetime" or "datenum".
%       Default format: "datetime".
%   ForceNew (name-value) - Whether to recompute the projection.
%       Default option: false.
%   SaveData (name-value) - Whether to save the projection.
%       Default option: true. An explicit request to save a recomputed field is disabled.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default option: false.
%   CallChain (name-value) - Calling functions to include in progress messages.
%       Default chain: the current function.
%
% Output arguments
%   slept - Slepian coefficients of the gravity field
%       Units: m/s^2 (POT) | kg/m^2 (SD)
%       Data type: DOUBLE
%       Dimension: [ndates x truncation] | [truncation x ndates]
%           (depending on the OutputFormat input)
%   stdSlept - Standard deviation of the Slepian coefficients
%       The data type and dimension are the same as for slept.
%   dates - Time stamps of the coefficients
%       The time stamps are the midpoints of the time intervals of the
%       input data.
%       Datatype: DATATIME | DOUBLE
%           (depending on the TimeFormat input)
%       Dimension: [ndates x 1]
%   domain - The domain
%       If there was buffering, this will be a XY array of coordinates,
%       which you can use with SPHAREA to get the Shannon number.
%   G - The unitary matrix of localisation coefficients
%   eigfun - A cell array with cosine/sine coefficients eigenfunctions
%   V - The eigenvalues in this ordering
%   N - The Shannon number
%
% See also
%   GRACE2PLMT (GRACE2PLMT_NEW), PLM2SLEP
%
% Last modified
%   2026/12/08, En-Chi Lee (williameclee@gmail.com)
%   2022/05/18, Chris Harig (charig@princeton.edu)
%   2012/06/26, F J Simons (fjsimons@alum.mit.edu)

function varargout = grace2slept_new(product, domain, L, phi, theta, omega, options)
    arguments (Input)
        product {mustBeGraceProduct} = {'CSR', 'RL06', 60}
        domain {mustBeNonempty, mustBeGraceDomain(domain, "projection")} = 'greenland'
        L double {mustBeBandwidth} = 60
        phi (1,1) double = 0
        theta (1,1) double = 0
        omega (1,1) double = 0
        options.Truncation {mustBeTruncation}
        options.Unit (1,1) string {mustBeMember(options.Unit, ["GRAV", "POT", "SD"])}
        options.TimeRange {mustBeNonempty, mustBeTimeRange}
        options.MoreRegionSpecs cell {mustBeNonempty}
        options.Deg1Correction (1,1) logical
        options.C20Correction (1,1) logical
        options.C30Correction (1,1) logical
        options.RecomputeDegree1 {mustBeGraceRecomputation} = false
        options.OutputFormat (1,1) string {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
        options.TimeFormat (1,1) string {mustBeMember(options.TimeFormat, ["datetime", "datenum"])} = "datetime"
        options.LoveNumSource (1,1) string = "ISSM"
        options.ForceNew (1,1) logical = false
        options.SaveData (1,1) logical
        options.BeQuiet (1,1) logical = false
        options.CallChain cell {mustBeNonempty}
    end

    cacheUnit = '';
    if isfield(options, 'Unit')
        cacheUnit = options.Unit;
    else
        options.Unit = "SD";
    end
    domainSpecs = {};
    if isfield(options, 'MoreRegionSpecs')
        domainSpecs = options.MoreRegionSpecs;
    end
    timelim = graceTimeRange(options);
    callChain = {mfilename};
    if isfield(options, 'CallChain')
        callChain = [options.CallChain, callChain];
    end

    product = resolveGraceProduct(product);
    corrections = gracecorrections(product{2}, options);

    domain = resolveGraceDomain(domain, domainSpecs{:});

    if ~isfield(options, 'SaveData')
        options.SaveData = true;
    elseif options.SaveData && ~isequal(options.RecomputeDegree1, false)
        warning(sprintf('%s:CannotSaveData', upper(mfilename)), ...
            'Saving data with recompute degree 1 is not supported');
        options.SaveData = false;
    end

    % Figure out if it's low-pass or band-pass
    bp = length(L) == 2;
    maxL = max(L);
    % The spherical harmonic dimension
    if ~bp
        ldim = (L + 1) ^ 2;
    else
        ldim = (L(2) + 1) ^ 2 - L(1) ^ 2;
    end

    % Check if you want the Shannon number of eigenfunctions
    truncation = ldim;
    if isfield(options, 'Truncation')
        truncation = options.Truncation;
    end
    if strcmp(truncation, 'N')
        truncation = ceil((L(end) + 1) ^ 2 * domain.Spharea);
    end

    % Output file
    outputPath = getoutputfile(domain, L, ...
        product, truncation, cacheUnit, bp, ...
        options);

    %% Loading existing data
    % If this expansion already exists, load it.  Otherwise, or if we force
    % it, make a new one (e.g. if you added extra months to the database).
    vars = {'slept', 'stdSlept', 'dates'};

    if ~options.ForceNew && exist(outputPath, 'file') && all(ismember(vars, who('-file', outputPath)))
        data = load(outputPath, vars{:});

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'localised GRACE data'));
        end

        [slept, stdSlept, dates] = ...
            formatoutput(data.slept, data.stdSlept, data.dates, timelim, options.OutputFormat, options.TimeFormat);

        if nargout <= 4
            varargout = {slept, stdSlept, dates, domain};
            return
        end

        [G, CC, V, N] = ...
            getslepianbasis(domain, L, phi, theta, omega, maxL, truncation, options.BeQuiet);
        varargout = {slept, stdSlept, dates, domain, G, CC, V, N};

        return
    end

    %% Processing GRACE data
    % Use GRACE2PLMT to get the GRACE data
    [plmt, stdPlmt, dates] = ...
        grace2plmt_new(product, options.Unit, "LoveNumSource", options.LoveNumSource, ...
        "OutputFormat", 'timefirst', "TimeFormat", 'datetime', ...
        "Deg1Correction", corrections.Deg1Correction, "C20Correction", corrections.C20Correction, ...
        "C30Correction", corrections.C30Correction, "RecomputeDegree1", options.RecomputeDegree1, ...
        "BeQuiet", options.BeQuiet, "CallChain", callChain);

    % Limit everything to the window bandwidth
    if size(plmt, 2) > addmup(maxL)
        plmt = plmt(:, 1:addmup(maxL), 1:4);
        stdPlmt = stdPlmt(:, 1:addmup(maxL), 1:4);
    elseif size(plmt, 2) < addmup(maxL)
        [order, degree] = addmon(maxL);
        plmt(:, 1:addmup(maxL), 1) = degree;
        plmt(:, 1:addmup(maxL), 2) = order;
    end

    [G, CC, V, N, ronmW] = ...
        getslepianbasis(domain, L, phi, theta, omega, maxL, truncation, options.BeQuiet);

    nDates = length(dates);
    % GRACE
    plmst = reshape(plmt(:, :, 3:4), [nDates, size(plmt, 2) * 2]);
    plmst = plmst(:, ronmW(1:(maxL + 1) ^ 2)); % nDates x nCoeffs
    slept = (G' * plmst')';
    % GRACE STD
    stdPlmst = reshape(stdPlmt(:, :, 3:4), [nDates, size(stdPlmt, 2) * 2]);
    stdPlmst = stdPlmst(:, ronmW(1:(maxL + 1) ^ 2)); % nDates x nCoeffs
    stdSlept = sqrt(((G .^ 2)' * (stdPlmst .^ 2)')');

    if options.SaveData
        save(outputPath, vars{:}, '-v7.3');

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'localised GRACE data'));
        end

    end

    [slept, stdSlept, dates] = ...
        formatoutput(slept, stdSlept, dates, timelim, options.OutputFormat, options.TimeFormat);

    % Collect output
    varargout = {slept, stdSlept, dates, domain, G, CC, V, N};

end

%% Subfunctions
function outputPath = getoutputfile(domain, L, ...
        product, truncation, unit, bp, ...
        options)

    % Folder
    if ~isempty(getenv('GRACE'))
        outputFolder = fullfile(getenv('GRACE'), ...
        'SlepianExpansions');
    else
        outputFolder = fullfile(getenv('IFILES'), ...
            'GRACE', 'SlepianExpansions');
    end

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    % File name
    if bp
        Lstr = sprintf('%i-%i', L(1), L(2));
    else
        Lstr = sprintf('%i', L);
    end

    productStr = sprintf('%s_%s_%d', product{:});

    if strcmpi(unit, 'SD')
         % Sanitize love number source for use in filenames (remove whitespace)
        loveNumSrcSanitized = regexprep(options.LoveNumSource, '\s+', '');
        unit = sprintf('%s_%s', unit, loveNumSrcSanitized);
    end

    switch domainType(domain)
        case 'polar'
            r = domain;

            outputFile = sprintf( ...
                'grace2slept-%s-CAP-%i-%s-%i-%s.mat', ...
                productStr, r, Lstr, truncation, unit);

        case {'geodomain', 'lonlat'}

            switch domainType(domain)
                case 'geodomain'
                    domainId = domain.Id;
                case 'lonlat'
                    domainId = hash(domain, 'sha1');
            end

            % The name of the save file
            outputFile = sprintf( ...
                'grace2slept-%s-%s-%s-%i-%s.mat', ...
                productStr, domainId, Lstr, truncation, unit);

    end

    if isfield(options, 'Deg1Correction') && ~options.Deg1Correction
        outputFile = strrep(outputFile, '.mat', '-nDeg1.mat');
    end

    if isfield(options, 'C20Correction') && ~options.C20Correction
        outputFile = strrep(outputFile, '.mat', '-nC20.mat');
    end

    if isfield(options, 'C30Correction') && ~options.C30Correction
        outputFile = strrep(outputFile, '.mat', '-nC30.mat');
    end

    outputPath = fullfile(outputFolder, outputFile);
end

% Get the auxiliary data (GLMALPHA, etc.)
function [G, CC, V, N, ronmW] = ...
        getslepianbasis(domain, L, phi, theta, omega, maxL, truncation, beQuiet)
    [~, ~, ~, lmcosiW, ~, ~, ~, ~, ~, ronmW] = addmon(maxL);

    if phi == 0 && theta == 0 && omega == 0
        [G, V, ~, ~, N] = glmalpha_new( ...
            domain, L, "J", truncation, "BeQuiet", beQuiet);
    else
        % Need to get a complete GLMALPHA but for the rotated basis
        % Definitely, "single-order" has lost its meaning here, but the MTAP
        % will still identify what the order of the unrotated original was
        [G, V, ~, ~, N] ...
            = glmalphapto(domain, L, phi, theta, omega);
        % Since GLMALPHAPTO currently has no option to limit a basis to J,
        % do it here
        G = G(:, 1:truncation);
    end

    % Sort by decreasing eigenvalue
    [V, sortId] = sort(V, 'descend');
    G = G(:, sortId);

    % If you don't do this, the eigenfunctions are ordered in the way
    %   that they correspond to single-orders back when, unrotated, they
    %   belonged to a polar cap, and the eigenvalues are sorted within
    %   these blocks. This is useful for, e.g. SPIE2009_1 a la SDSNEEUW.
    % Collect the eigenvector output into a format that PLM2XYZ knows how to interpret
    CC = cell(1, size(G, 2));

    for j = 1:size(G, 2)
        % Create the blanks
        cosi = lmcosiW(:, 3:4);
        % Stick in the coefficients of the 1st eigentaper
        cosi(ronmW) = G(:, j);
        % Construct the full matrix
        CC{j} = [lmcosiW(:, 1:2), cosi];
    end

end

% Format outputs
function [slept, stdSlept, dates] = ...
        formatoutput(slept, stdSlept, dates, timelim, outputFmt, timeFmt)

    if ~isempty(timelim)
        isValidTime = dates >= timelim(1) & dates <= timelim(2);
        slept = slept(isValidTime, :);
        stdSlept = stdSlept(isValidTime, :);
        dates = dates(isValidTime);
    end

    if strcmp(outputFmt, 'traditional')
        slept = permute(slept, [2, 1]);
        stdSlept = permute(stdSlept, [2, 1]);
    end

    if strcmp(timeFmt, 'datenum')
        dates = datenum(dates); %#ok<DATNM>
    end

end

% Figute out which type of domain is used
function domainType = domainType(domain)

    if isa(domain, 'GeoDomain')
        domainType = 'geodomain';
    elseif isnumeric(domain) && isscalar(domain)
        domainType = 'polar';
    elseif isnumeric(domain) && size(domain, 2) == 2
        domainType = 'lonlat';
    else
        error('Unknown domain type')
    end

end



function mustBeBandwidth(value)
    if isempty(value) || numel(value) > 2
        error('ULMO:grace2slept_new:InvalidInput', 'Specify a scalar or a pair of bandwidths.');
    end
end

function mustBeTruncation(value)
    if ~(strcmp(value, 'N') || ...
            (isnumeric(value) && isscalar(value) && value > 0))
        error('ULMO:grace2slept_new:InvalidInput', 'Specify a positive truncation or N.');
    end
end
