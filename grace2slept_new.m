%% GRACE2SLEPT_NEW - Takes GRACE data created by GRACE2PLMT and projects onto a Slepian basis.
%
% Syntax
%   [slept, stdSlept, dates] = GRACE2SLEPT_NEW(product, domain, L)
%   [slept, stdSlept, dates] = ...
%       GRACE2SLEPT_NEW(product, domain, L, phi, theta, omega, Truncation)
%   [slept, stdSlept, dates] = GRACE2SLEPT_NEW(__, 'Name', Value)
%   [__, domain, G, eigfun, V, N] = GRACE2SLEPT_NEW(__)
%
% Input arguments
%   product - The name of the data product
%       This is a cell array with three parts:
%       - the data center ('CSR', 'GFZ', or 'JPL'),
%       - the release level ('RL04', 'RL05', or 'RL06'),
%       - the dataproduct bandwidth.
%       The default product is {'CSR', 'RL06', 60}.
%       Data type: cell array
%   domain - Concentration region or polar cap radius in degrees
%       - A string of the domain of interest. It must be a function that
%           returns the coordinates of the domain.
%       - A cell array of the domain of interest (string) and the buffer
%           value (scalar): {domain, buf}.
%       - An N-by-2 matrix of the domain of interest in [lon, lat] format.
%       - A GeoDomain object.
%       A domain cell can specify the buffer distance in degrees.
%   L - Bandwidth of the window
%       - A scalar value for the highpass bandwidth of the window.
%       - A 2-element vector for the bandpass bandwidth of the window.
%       The default value is 60.
%       Data type: numeric (array)
%   phi, theta, omega - Longitude, colatitude, and anticlockwise azimuthal
%       rotation of the center of the tapers in degrees
%   Truncation - Number of largest eigenfunctions in which to expand
%       - 'N': The Shannon number of eigenfunctions.
%       The default is all of them.
%   Unit - Unit of the output
%       See GRACE2PLMT (GRACE2PLMT_NEW) for the available options. This
%       function does not check the vailidity of the input.
%       The default option is whatever the default is for GRACE2PLMT (as of
%       right now, SD).
%       Data type: char | []
%   LoveNumSource - Source of load Love numbers
%       - 'ISSM': Love numbers from the Ice Sheet System Model (ISSM)
%       - 'Wahr': Love numbers as used in slepian_delta package
%       - 'ALMA3 <model>': Love numbers from the ALMA3 models (currently
%           has to be added manually)
%       The default source is 'ISSM'.
%   Deg1Correction, C20Correction, C30Correction - Logical flag to apply
%       the degree 1, C20, or C30 corrections using the techinical notes
%       See GRACE2PLMT (GRACE2PLMT_NEW) for more details.
%       The default options are whatever the default is for GRACE2PLMT (as
%       of right now, true).
%       Data type: logical | []
%   RecomputeDegree1 - Logical flag to recompute the degree 1 coefficients
%       See GRACE2PLMT (GRACE2PLMT_NEW) for more details.
%       The default option is whatever the default is for GRACE2PLMT (as
%       of right now, no recomputation).
%       Data type: logical | char | cell array | ([])
%   TimeRange - Time range of the output
%       When specified, the output will be truncated to the specified time
%       range.
%       The default time range is [] (all available data).
%       Data type: datetime array | ([numeric] array)
%   ForceNew - Logical flag to force reprocess of the data
%       The default option is false.
%       Data type: logical | ([numeric])
%	SaveData - Logical flag to save the data
%		- true: Save the data to disk.
%		- false: Do not save the data to disk.
%       When recomputing the degree 1 coefficients, no data is saved.
%		The default option is true.
%		Data types: logical | ([numeric])
%	BeQuiet - Logical flag to print messages
%		- true: Suppress all messages.
%		- false: Print all messages (usually for debugging).
%		The default option is false.
%		Data types: logical | ([numeric])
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

function varargout = grace2slept_new(product, domain, bandwidth, inputPhi, inputTheta, inputOmega, inputTruncation, ...
        unit, timeRange, inputForceNew, inputMoreRegionSpecs, options)
    arguments (Input)
        product {mustBeProduct} = {'CSR', 'RL06', 60}
        domain = 'greenland'
        bandwidth = 60
        inputPhi = 0
        inputTheta = 0
        inputOmega = 0
        inputTruncation = []
        unit = []
        timeRange = []
        inputForceNew = false
        inputMoreRegionSpecs = {}
        options.Product {mustBeProduct} = product
        options.Domain {mustBeDomain} = domain
        options.L {mustBeBandwidth} = bandwidth
        options.phi {mustBeNumeric, mustBeScalarOrEmpty} = inputPhi
        options.theta {mustBeNumeric, mustBeScalarOrEmpty} = inputTheta
        options.omega {mustBeNumeric, mustBeScalarOrEmpty} = inputOmega
        options.Truncation {mustBeTruncation} = inputTruncation
        options.Unit {mustBeUnit} = unit
        options.TimeRange {mustBeDates} = timeRange
        options.ForceNew {mustBeNumericOrLogical, mustBeScalarOrEmpty} = inputForceNew
        options.MoreRegionSpecs {mustBeA(options.MoreRegionSpecs, "cell")} = inputMoreRegionSpecs
        options.Deg1Correction {mustBeNumericOrLogical, mustBeScalarOrEmpty} = []
        options.C20Correction {mustBeNumericOrLogical, mustBeScalarOrEmpty} = []
        options.C30Correction {mustBeNumericOrLogical, mustBeScalarOrEmpty} = []
        options.RecomputeDegree1 {mustBeRecomputation} = []
        options.OutputFormat {validatestring(options.OutputFormat, {'timefirst', 'traditional'})} = 'timefirst'
        options.TimeFormat {validatestring(options.TimeFormat, {'datetime', 'datenum'})} = 'datetime'
        options.LoveNumSource (1,1) string = "ISSM"
        options.SaveData {mustBeNumericOrLogical, mustBeScalarOrEmpty} = []
        options.BeQuiet (1,1) {mustBeNumericOrLogical} = false
        options.CallChain {mustBeA(options.CallChain, "cell")} = {}
    end

    product = options.Product;
    domain = options.Domain;
    L = options.L;
    phi = options.phi;
    theta = options.theta;
    omega = options.omega;
    unit = char(options.Unit);
    loveNumSrc = char(options.LoveNumSource);
    domainSpecs = options.MoreRegionSpecs;
    truncation = options.Truncation;
    timelim = options.TimeRange;
    forceNew = ~isempty(options.ForceNew) && logical(options.ForceNew);
    saveData = isempty(options.SaveData) || logical(options.SaveData);
    beQuiet = logical(options.BeQuiet);
    deg1corr = logical(options.Deg1Correction);
    c20corr = logical(options.C20Correction);
    c30corr = logical(options.C30Correction);
    redoDeg1 = options.RecomputeDegree1;
    outputFmt = options.OutputFormat;
    timeFmt = options.TimeFormat;
    callChain = [options.CallChain, {mfilename}];

    % Empty positional placeholders select the same region and rotation as omission.
    if isempty(product)
        product = {'CSR', 'RL06', 60};
    end
    if isempty(domain)
        domain = 'greenland';
    end
    if isempty(L)
        L = 60;
    end
    if isempty(phi)
        phi = 0;
    end
    if isempty(theta)
        theta = 0;
    end
    if isempty(omega)
        omega = 0;
    end

    if isnumeric(product{2})
        product{2} = ['RL0', num2str(product{2})];
    end

    % Change the domain to a GeoDomain object if appropriate
    if ischar(domain) || isstring(domain) && exist(domain, 'file')
        domain = GeoDomain(domain, domainSpecs{:});
    elseif iscell(domain) && length(domain) == 2
        domain = ...
            GeoDomain(domain{1}, "Buffer", domain{2}, ...
            domainSpecs{:});
    elseif iscell(domain) && length(domain) >= 3
        domain = GeoDomain(domain{:}, domainSpecs{:});
    end

    disp(redoDeg1)

    if (~isempty(redoDeg1) && ~(islogical(redoDeg1) && ~redoDeg1)) && ...
            (~isempty(options.SaveData) && options.SaveData)
        warning(sprintf('%s:CannotSaveData', upper(mfilename)), ...
        'Saving data with recompute degree 1 is not supported')
        saveData = false;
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
    if strcmp(truncation, 'N')
        truncation = ceil((L(end) + 1) ^ 2 * domain.Spharea);
    elseif isempty(truncation)
        truncation = ldim;
    end

    % Output file
    outputPath = getoutputfile(domain, L, ...
        product, truncation, unit, bp, ...
        deg1corr, c20corr, c30corr, loveNumSrc);

    %% Loading existing data
    % If this expansion already exists, load it.  Otherwise, or if we force
    % it, make a new one (e.g. if you added extra months to the database).
    vars = {'slept', 'stdSlept', 'dates'};

    if ~forceNew && exist(outputPath, 'file') && all(ismember(vars, who('-file', outputPath)))
        data = load(outputPath, vars{:});

        if ~beQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'localised GRACE data'));
        end

        [slept, stdSlept, dates] = ...
            formatoutput(data.slept, data.stdSlept, data.dates, timelim, outputFmt, timeFmt);

        if nargout <= 4
            varargout = {slept, stdSlept, dates, domain};
            return
        end

        [G, CC, V, N] = ...
            getslepianbasis(domain, L, phi, theta, omega, maxL, truncation, beQuiet);
        varargout = {slept, stdSlept, dates, domain, G, CC, V, N};

        return
    end

    %% Processing GRACE data
    % Use GRACE2PLMT to get the GRACE data
    [plmt, stdPlmt, dates] = ...
        grace2plmt_new(product{:}, "Unit", unit, "LoveNumSource", loveNumSrc, ...
        "OutputFormat", 'timefirst', "TimeFormat", 'datetime', ...
        "Deg1Correction", deg1corr, "C20Correction", c20corr, "C30Correction", c30corr, "RecomputeDegree1", redoDeg1, ...
        "BeQuiet", beQuiet, "CallChain", callChain);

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
        getslepianbasis(domain, L, phi, theta, omega, maxL, truncation, beQuiet);

    nDates = length(dates);
    % GRACE
    plmst = reshape(plmt(:, :, 3:4), [nDates, size(plmt, 2) * 2]);
    plmst = plmst(:, ronmW(1:(maxL + 1) ^ 2)); % nDates x nCoeffs
    slept = (G' * plmst')';
    % GRACE STD
    stdPlmst = reshape(stdPlmt(:, :, 3:4), [nDates, size(stdPlmt, 2) * 2]);
    stdPlmst = stdPlmst(:, ronmW(1:(maxL + 1) ^ 2)); % nDates x nCoeffs
    stdSlept = sqrt(((G .^ 2)' * (stdPlmst .^ 2)')');

    if saveData
        save(outputPath, vars{:}, '-v7.3');

        if ~beQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'localised GRACE data'));
        end

    end

    [slept, stdSlept, dates] = ...
        formatoutput(slept, stdSlept, dates, timelim, outputFmt, timeFmt);

    % Collect output
    varargout = {slept, stdSlept, dates, domain, G, CC, V, N};

end

%% Subfunctions
function outputPath = getoutputfile(domain, L, ...
        product, truncation, unit, bp, ...
        deg1corr, c20corr, c30corr, loveNumSrc)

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

    productStr = [product{1}, '_', product{2}, '_', num2str(product{3})];

    if strcmpi(unit, 'SD')
         % Sanitize love number source for use in filenames (remove whitespace)
        loveNumSrcSanitized = regexprep(loveNumSrc, '\s+', '');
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

    if ~deg1corr
        outputFile = strrep(outputFile, '.mat', '-nDeg1.mat');
    end

    if ~c20corr
        outputFile = strrep(outputFile, '.mat', '-nC20.mat');
    end

    if ~c30corr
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

function mustBeProduct(value)
    if ~(isempty(value) || (iscell(value) && numel(value) == 3))
        error('ULMO:grace2slept_new:InvalidInput', 'Specify the product as {centre, release, degree}.');
    end
end

function mustBeDomain(value)
    if ~(isempty(value) || ischar(value) || isstring(value) || iscell(value) || ...
            isa(value, 'GeoDomain') || (isnumeric(value) && (isscalar(value) || size(value, 2) == 2)))
        error('ULMO:grace2slept_new:InvalidInput', 'Specify a geographic domain.');
    end
end

function mustBeBandwidth(value)
    if ~(isnumeric(value) && numel(value) <= 2)
        error('ULMO:grace2slept_new:InvalidInput', 'Specify a scalar or a pair of bandwidths.');
    end
end

function mustBeTruncation(value)
    if ~(isempty(value) || strcmp(value, 'N') || ...
            (isnumeric(value) && isscalar(value) && value > 0))
        error('ULMO:grace2slept_new:InvalidInput', 'Specify a positive truncation or N.');
    end
end

function mustBeUnit(value)
    if ~(isempty(value) || ischar(value) || isstring(value))
        error('ULMO:grace2slept_new:InvalidInput', 'Specify an output unit.');
    end
end

function mustBeDates(value)
    if ~(isempty(value) || isdatetime(value) || isnumeric(value))
        error('ULMO:grace2slept_new:InvalidInput', 'Specify datetime or numeric epoch bounds.');
    end
end

function mustBeRecomputation(value)
    if ~(isempty(value) || islogical(value) || iscell(value) || ischar(value))
        error('ULMO:grace2slept_new:InvalidInput', 'Specify a logical flag, a GIA model or solver arguments.');
    end
end
