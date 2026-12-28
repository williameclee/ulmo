%% SOLVEDEGREE1 - Jointly estimates low-degree GRACE coefficients.
% Estimates degree 1 and optional C20/C30 and C21/S21 pairs using an ocean
% constraint and the specified GIA model, following Sun et al. (2016).
%
% Syntax
%   [coeffs, coeffStds, dates] = ulmo.sle.solveDegree1()
%   [coeffs, coeffStds, dates] = ulmo.sle.solveDegree1(product, ...
%       Lused, Lsle=96, GiaModel="ice6gd", OceanDomain=domain)
%   [coeffs, coeffStds, dates, gracePlmt, coeffLocs] = ulmo.sle.solveDegree1(__)
%   [coeffs, coeffStds, dates] = ulmo.sle.solveDegree1(__, "IncludeC21S21", true)
%   [coeffs, coeffStds, dates] = ulmo.sle.solveDegree1(__, RotationFeedback=false)
%   [coeffs, coeffStds, dates] = ulmo.sle.solveDegree1(__, OceanKernel=O, ...
%       EarthResponseKernel=G, ForcingKernel=F, RotationFeedback=false)
%
% Input arguments
%   product (optional) - GRACE source as {centre, release, source degree}.
%       Accepts GSM and CSR mascon (GSU) harmonics.
%       See grace_sh_products.csv for supported centres, releases and source degrees.
%       Default product: {'CSR', 'RL06', 60}.
%   Lused (optional) - Truncation degree for the GRACE coefficients.
%       Default truncation: the resolved source degree.
%   Lsle (name-value) - SLE bandwidth.
%       Default bandwidth: 96.
%   GiaModel (name-value) - GIA model name.
%       Default model: 'ice6gd'.
%   OceanDomain (name-value) - ulmo.GeoRegion used for the ocean constraint.
%       Default domain: ulmo.GeoRegion('alloceans', "Buffer", 0.5).
%   C2030Correction - Input SLR series ("TN14", "TN11e" or "none").
%       Defaults to "TN14" for RL06 and "none" for RL05.
%   IncludeC2030 (name-value) - Whether to estimate C20 and C30 together.
%       When true, both GRACE reads skip the SLR replacement.
%       Default option: false.
%   IncludeC21S21 (name-value) - Also estimate C21 and S21 jointly.
%       Scalar logical.
%       Default option: false.
%   Method (name-value) - Method used for the ocean constraint.
%       'fingerprint': use the elastic SLE; 'uniform': use a uniform ocean load.
%       Default method: 'fingerprint'.
%   RotationFeedback (name-value) - Whether to include rotational feedback.
%       Applies to Method='fingerprint'; ignored for Method='uniform'.
%       Fingerprint caches use -SLFrot with rotational feedback and -SLF without it.
%       Default option: true.
%   OceanKernel (name-value) - Precomputed ocean-localisation matrix.
%       Must match OceanDomain and Lsle, in kernelorder(Lsle) order.
%       Size: ((Lsle+1)^2, (Lsle+1)^2). Unit: dimensionless.
%       When omitted, ulmo.slepian.kernelcp computes or loads the kernel.
%   EarthResponseKernel (name-value) - Precomputed elastic Earth response.
%       Supply together with ForcingKernel. Both matrices must use the
%       same ocean geometry, Lsle, kernelorder(Lsle) and RotationFeedback
%       as this solution, with the CF frame and ISSM Love numbers.
%       Ignored for Method='uniform'.
%       Size and ordering: same as OceanKernel. Unit: dimensionless.
%       When omitted, the solver constructs both SLE kernels.
%   ForcingKernel (name-value) - Precomputed mass-constrained forcing matrix.
%       Supply together with EarthResponseKernel under the same conditions.
%       Ignored for Method='uniform'.
%       Size and ordering: same as OceanKernel. Unit: dimensionless.
%       When omitted, the solver constructs both SLE kernels.
%   TimeRange (name-value) - Inclusive start and end dates for the output.
%       Size: (1, 2) or (2, 1).
%       Default range: all dates.
%   Unit (name-value) - Output coefficient unit.
%       'SD': surface mass density in kg/m^2, equivalent to mm of fresh
%       water. 'GRAV' and 'POT' follow the CONVERTGRAVITY conventions.
%       Default unit: 'SD'.
%   RelativeTolerance (name-value) - Relative residual for response-map solves.
%       Default tolerance: 1e-12.
%   Tolerance (name-value) - Positive absolute low-degree residual tolerance.
%       Unit: kg/m^2.
%       Default tolerance: 1e-6.
%   SleMaxIter (name-value) - Maximum iterations per response-map solve.
%       Default iteration limit: 100.
%   ForceNew (name-value) - Whether to bypass the coefficient cache.
%       Default option: false.
%   SaveData (name-value) - Whether to save computed coefficients.
%       Default option: true.
%   BeQuiet (name-value) - Whether to report progress.
%       false: messages and waitbar; 0.5: messages only; true: silent.
%       Default reporting level: 0.5.
%
% Output arguments
%   coeffs - Estimated coefficients.
%       Column order: C10, C11, S11, optional pair C20, C30, then
%       optional C21, S21. N is the number of dates and
%       K = 3 + 2 * IncludeC2030 + 2 * IncludeC21S21.
%       Size: (N, K).
%       Unit: selected Unit; 'SD' uses kg/m^2.
%   coeffStds - Formal standard deviations.
%       Uses the same coefficient order as coeffs. GIA uncertainty is
%       not included.
%       CSR mascon files can report zero formal standard deviations.
%       These coefficients contribute zero to the propagated variance,
%       so coeffStds can underestimate the uncertainty.
%       Size: (N, K).
%       Unit: same as coeffs.
%   dates - Coefficient epochs as a datetime column vector.
%       Size: (N, 1).
%   gracePlmt - GRACE field with the estimated coefficients inserted.
%       The four columns are degree, order, cosine and sine coefficients.
%       Uses the GRACE reader's epoch order; coeffs, coeffStds and dates
%       retain the solved epoch order. Every GRACE epoch must have an estimate.
%       Size: (N, addmup(Ldata), 4), where Ldata is the resolved source degree.
%       Unit: selected Unit for coefficient columns.
%   coeffLocs - Locations corresponding to columns of coeffs.
%       Each row is [lmcosi row, cosine/sine selector (1/2)].
%       Size: (K, 2).
%
% Output file content
%   creationDate - UTC datetime when the cache was written.
%
% Notes
%   Supplied kernels are assumed to match those used for cached coefficients.
%   Existing coefficients are loaded normally unless ForceNew=true. Kernels
%   are validated and used only when coefficients must be computed. SaveData
%   controls writes to the filename for the selected settings.
%
%   Match the selected ocean coefficients of the observed load and SLE:
%       D = EU^T * O * A^(-1) * KF * (I - O),
%       A = I - KS,
%       DU = D * EU - EU^T * O * EU,
%       DnotU = EU^T * O * EnotU - D * EnotU,
%       DU * LU = DnotU * LnotU,
%       T = DU \ DnotU,
%       LU = T * LnotU.
%   where:
%     - O: Ocean localisation kernel (ocnKer)
%     - KS: RSL load's response kernel to itself
%     - KF: RSL load's response kernel to forcing (forcKer)
%     - EU: Unit vectors selecting the unknown coefficients (coeffIds)
%     - EnotU: Unit vectors selecting the known coefficients (knownIds)
%     - D: Selected ocean response
%     - DU: Unknown-coefficient constraint matrix (unknownConstraint)
%     - DnotU: Known-coefficient constraint matrix (knownConstraint)
%     - T: Map from known to unknown loads (known2unknownMap)
%     - LnotU: Known load coefficients (known(knownIds,:))
%     - LU: Estimated load coefficients (coeffs before transposing)
%   For Method='uniform', it instead uses
%       D = -(EU^T * O * e00 / O00) * e00^T * (I - O),
%   where O00 = ocnKer(1,1) and e00 selects the first (C00) coefficient.
%
%   Independent known-coefficient variances propagate as
%       V[LU] = (T.^2) * V[LnotU].
%   where:
%     - V[LnotU]: Input variances (knownStd(knownIds,:).^2)
%   The variance formula assumes C[LnotU] is diagonal.
%
%   Check the ocean constraint before restoring GIA:
%       residual = DU * LU - DnotU * LnotU.
%   Each entry must be within Tolerance, in kg/m^2.
%
%   GIA is removed for degrees >= 2 during estimation and restored for
%   estimated coefficients of those degrees. Degree 1 remains GIA-free.
%   GIA uncertainty is excluded.
%
% References
%   Sun, Y, Ditmar, P, and Riva, REM. (2015). Observed changes
%       in the Earth's dynamic oblateness from GRACE data and geophysical
%       models. Journal of Geodesy, 90:81-89. doi: 10.1007/s00190-015-0852-y.
%   Sun, Y, Riva, REM, and Ditmar, P. (2016). Optimizing estimates
%       of annual variations and trends in geocenter motion and J2 from a
%       combination of GRACE data and geophysical models. Journal of
%       Geophysical Research: Solid Earth, 121(11):8352-8370.
%       doi: 10.1002/2016JB013073.
%
% See also
%   ulmo.gia.gia2plmt, ulmo.grace.grace2plmt, GRACE2FINGERPRINT, ulmo.sle.solveSle,
%   ulmo.sle.locateLowDegreeCoefficients
%
% Created by
%   2025/03/18, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function varargout = solveDegree1(product, Lused, options)
    arguments (Input)
        product {mustBeGraceSHProduct} = {'CSR', 'RL06', 60}
        Lused (1,1) double {mustBePositive} = product{3}
        options.Lsle (1,1) double {mustBePositive} = 96
        options.GiaModel (1,1) string = "ice6gd"
        options.OceanDomain (1,1) ulmo.GeoRegion = ulmo.GeoRegion('alloceans', 'Buffer', 0.5)
        options.IncludeC2030 (1,1) logical = false
        options.C2030Correction (1,1) string {mustBeMember(options.C2030Correction, ["TN14", "TN11e", "none"])}
        options.Method (1,1) string {mustBeMember(options.Method, ["fingerprint", "uniform"])} = "fingerprint"
        options.TimeRange {mustBeNonempty, mustBeTimeRange}
        options.Unit (1,1) string {mustBeMember(options.Unit, ["GRAV", "POT", "SD"])} = "SD"
        options.IncludeC21S21 (1,1) logical = false
        options.RotationFeedback (1,1) logical = true
        options.OceanKernel double {mustBeNonempty}
        options.EarthResponseKernel double {mustBeNonempty}
        options.ForcingKernel double {mustBeNonempty}
        options.RelativeTolerance (1,1) double {mustBeFinite, mustBePositive, mustBeLessThan(options.RelativeTolerance, 1)} = 1e-12
        options.Tolerance (1,1) double {mustBeFinite, mustBePositive} = 1e-6
        options.SleMaxIter (1,1) double {mustBeFinite, mustBeInteger, mustBePositive} = 100
        options.ForceNew (1,1) logical = false
        options.SaveData (1,1) logical = true
        options.BeQuiet (1,1) double = 0.5
        options.CallChain cell {mustBeNonempty}
    end

    product = resolveGraceSHProduct(product);
    % A fixed source degree can differ from the requested degree in the arguments block
    if nargin < 2
        Lused = product{3};
    end

    giaMdl = options.GiaModel;
    timelim = graceTimeRange(options);
    beQuiet = options.BeQuiet * 2;
    callChain = {['ulmo.sle.', mfilename]};
    if isfield(options, 'CallChain')
        callChain = [options.CallChain, callChain];
    end

    options.C2030Correction = gracecorrections(product{2}, options).C2030Correction;
    if options.IncludeC2030
        if options.Lsle < 3
            error('ULMO:solvedegree1:InsufficientDegree', 'Estimating C20 and C30 requires Lsle >= 3.');
        end
        options.C2030Correction = "none";
    end

    if ~isempty(regexp(lower(giaMdl), '^ice[-]?6g[_-]?d$', 'once'))
        giaMdl = 'ICE6GD';
    elseif contains(lower(giaMdl), 'caron')
        giaMdl = replace(giaMdl, 'caron', 'Caron');
    elseif contains(lower(giaMdl), 'paulson')
        giaMdl = replace(giaMdl, 'paulson', 'Paulson');
    end

    [coeffLocs, coeffIds, degrees] = ulmo.sle.locateLowDegreeCoefficients( ...
        options.IncludeC2030, options.IncludeC2030, options.IncludeC21S21);
    dataPath = getoutputfile(product, Lused, giaMdl, options);

    vars = {'coeffs', 'coeffStds', 'dates'};

    if ~options.ForceNew && exist(dataPath, 'file') && ...
            all(ismember(vars, who('-file', dataPath)))
        data = load(dataPath, vars{:});

        if beQuiet <= 1
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                callchaintext(callChain), filehref(dataPath, 'recomputed degree-1 data'));
        end

        varargout = formatoutput(data.coeffs, data.coeffStds, data.dates, ...
            timelim, options.Unit, nargout, coeffLocs, degrees, ...
            product, beQuiet, options.C2030Correction, options.SaveData);

        return

    end

    [coeffs, coeffStds, dates] = solveDegree1Core( ...
        product, Lused, giaMdl, coeffLocs, coeffIds, beQuiet, options);

    if options.SaveData
        creationDate = datetime('now', 'TimeZone', 'UTC');
        save(dataPath, 'coeffs', 'coeffStds', 'dates', 'creationDate');

        if beQuiet <= 1
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(dataPath, 'recomputed degree-1 data'));
        end

    end

    varargout = formatoutput(coeffs, coeffStds, dates, timelim, options.Unit, nargout, ...
        coeffLocs, degrees, product, beQuiet, options.C2030Correction, options.SaveData);

end

% Heart of the programme
function [coeffs, coeffStds, dates] = solveDegree1Core( ...
        product, Lused, giaMdl, coeffLocs, coeffIds, beQuiet, options)
    %% Initialisation
    nCoeffs = numel(coeffIds);
    kerOrder = kernelorder(options.Lsle);

    %% Data and kernel preparation
    validatekernels(options, options.Lsle);
    [sdPlmt, sdStdPlmt, giaPlmt, dates] = ...
        preparedata(product, Lused, options.Lsle, giaMdl, coeffLocs, beQuiet, options.C2030Correction, options.SaveData);

    if isfield(options, 'OceanKernel')
        ocnKer = options.OceanKernel;
    else
        ocnKer = ulmo.slepian.kernelcp(options.Lsle, options.OceanDomain, "BeQuiet", beQuiet);
    end

    if options.Method == "fingerprint"
        if isfield(options, 'EarthResponseKernel')
            earthRespKer = options.EarthResponseKernel;
            forcKer = options.ForcingKernel;
        else
            [earthRespKer, forcKer] = prepareSleKernels(options.Lsle, ocnKer, ...
                RotationFeedback = options.RotationFeedback);
        end
    else
        earthRespKer = [];
        forcKer = [];
    end

    %% Ocean constraint
    % T = DU \ DnotU; reuse the map for every epoch
    [kn2unknMap, knIds, ~, unknCstr, knCstr] = prepareLowDegreeMap( ...
        ocnKer, earthRespKer, forcKer, coeffIds, Method = options.Method, ...
        RelativeTolerance = options.RelativeTolerance, MaxIter = options.SleMaxIter);
    % Pack loads and standard deviations with epochs in columns
    known = packcoeffs(sdPlmt, kerOrder);
    knownStd = packcoeffs(sdStdPlmt, kerOrder);
    % LU = T * LnotU
    coeffs = kn2unknMap * known(knIds, :);
    % sqrt(V[LU]) = sqrt((T.^2) * V[LnotU])
    coeffStds = sqrt((kn2unknMap .^ 2) * knownStd(knIds, :) .^ 2);

    if any(~isfinite(coeffs), 'all') || any(~isfinite(coeffStds), 'all')
        error('ULMO:solvedegree1:NonFiniteIterate', ...
        'Estimated coefficients or uncertainties became nonfinite.');
    end

    % Check DU * LU - DnotU * LnotU in surface mass density units.
    resid = unknCstr * coeffs - knCstr * known(knIds, :);

    if max(abs(resid), [], 'all') > options.Tolerance
        error('ULMO:solvedegree1:NonConvergence', ...
            ['The low-degree constraint residual (max: %.5g) exceeds tolerance (%.5g); ', ...
         'the relative tolerance (%.5g) in the response map solver is likely too high.'], ...
            max(abs(resid), [], 'all'), options.Tolerance, options.RelativeTolerance);
    end

    coeffs = coeffs'; % traditional -> timefirst
    coeffStds = coeffStds'; % traditional -> timefirst

    %% Postprocessing and output
    % Restore the GIA signal for every estimated coefficient of degree >= 2.
    for iCoeff = 4:nCoeffs
        coeffs(:, iCoeff) = coeffs(:, iCoeff) + ...
            squeeze(giaPlmt(:, coeffLocs(iCoeff, 1), 2 + coeffLocs(iCoeff, 2)));
    end

end

%% PREPAREDATA - Loads known GRACE fields and subtract GIA
% Signal and STD use traditional lmcosi layout at Lsle, with unknown
% coefficients zeroed. GIA retains timefirst layout for restoration.
function [sdPlmt, sdStdPlmt, giaPlmt, dates] = preparedata( ...
        prod, Lused, Lsle, giaMdl, coeffLocs, beQuiet, c2030Correction, saveData)
    [sdPlmt, sdStdPlmt, dates] = ulmo.grace.grace2plmt(prod, "SD", ...
        "Deg1Correction", false, "C2030Correction", c2030Correction, ...
        "SaveData", saveData, ...
        "OutputFormat", 'timefirst', "TimeFormat", 'datetime', ...
        "BeQuiet", beQuiet);
    % First truncate, then pad
    sdPlmt = ensureplmdegree(sdPlmt, Lused);
    sdPlmt = ensureplmdegree(sdPlmt, Lsle);
    sdStdPlmt = ensureplmdegree(sdStdPlmt, Lused);
    sdStdPlmt = ensureplmdegree(sdStdPlmt, Lsle);

    % Remove GIA signal for l >= 2, l <= 1 is not used anyway
    giaPlmt = ulmo.gia.gia2plmt(dates, char(giaMdl), "L", Lsle, ...
        "OutputFormat", 'timefirst', "BeQuiet", beQuiet);
    sdPlmt(:, 4:end, 3:4) = sdPlmt(:, 4:end, 3:4) - giaPlmt(:, 4:end, 3:4);
    % Ignore STD of GIA for now

    sdPlmt = permute(sdPlmt, [2, 3, 1]); % timefirst -> traditional
    sdStdPlmt = permute(sdStdPlmt, [2, 3, 1]); % timefirst -> traditional
    % The estimated coefficients are unknown in both known input fields.
    sdPlmt = putcoeffs(sdPlmt, 0, coeffLocs);
    sdStdPlmt = putcoeffs(sdStdPlmt, 0, coeffLocs);
end

%% Subfunctions
% Parse input arguments
% Validate caller-supplied matrices when computing coefficients.
function validatekernels(options, L)
    names = {'OceanKernel', 'EarthResponseKernel', 'ForcingKernel'};
    nCoeffs = (L + 1) ^ 2;

    for k = 1:numel(names)
        if ~isfield(options, names{k})
            continue
        end

        matrix = options.(names{k});
        if ~isreal(matrix) || ~isequal(size(matrix), [nCoeffs, nCoeffs])
            error('ULMO:solvedegree1:InvalidKernel', ...
                '%s must be a real (Lsle+1)^2 by (Lsle+1)^2 matrix.', names{k});
        end

        % Bound validation memory for dense high-degree ocean kernels.
        for first = 1:256:nCoeffs

            if any(~isfinite(matrix(:, first:min(first + 255, nCoeffs))), 'all')
                error('ULMO:solvedegree1:InvalidKernel', ...
                    '%s must contain only finite values.', names{k});
            end

        end

    end

    if isfield(options, 'OceanKernel') && options.OceanKernel(1, 1) <= 0
        error('ULMO:solvedegree1:InvalidKernel', ...
        'OceanKernel must have positive ocean area in (1,1).');
    end

    if xor(isfield(options, 'EarthResponseKernel'), isfield(options, 'ForcingKernel'))
        error('ULMO:solvedegree1:IncompleteSleKernels', ...
        'Supply EarthResponseKernel and ForcingKernel together.');
    end

end

% Get the input and output file names
function outPath = getoutputfile(prod, Lused, giaMdl, options)
    outFolder = fullfile(getenv('GRACEDATA'), 'Degree1', 'new');

    if ~exist(outFolder, 'dir')
        mkdir(outFolder);
    end

    moreCoeffFlag = '';

    if options.IncludeC2030
        moreCoeffFlag = 'C2030';
    end

    if options.IncludeC21S21
        moreCoeffFlag = [moreCoeffFlag, 'C21S21'];
    end

    if ~isempty(moreCoeffFlag)
        moreCoeffFlag = ['-W', moreCoeffFlag];
    end

    switch options.Method
        case 'fingerprint'
            mthdFlag = '-SLF';
            if options.RotationFeedback
                mthdFlag = '-SLFrot';
            end

        case 'uniform'
            mthdFlag = '-uniform';
    end

    prodFlag = (sprintf('%s%s%d', erase(prod{1}, " "), prod{2}(3:end), prod{3}));
    if options.C2030Correction ~= "none"
        prodFlag = sprintf('%s_%s', prodFlag, options.C2030Correction);
    end
    deg1Flag = sprintf('%s%s-Ld%d_Ls%d-%s%s', ...
        giaMdl, moreCoeffFlag, ...
        Lused, options.Lsle, options.OceanDomain.Id, mthdFlag);

    outFile = sprintf('%s-%s-SD.mat', prodFlag, deg1Flag);

    outPath = fullfile(outFolder, outFile);
end

% Format the output
function out = formatoutput( ...
        coeffs, coeffStds, dates, timelim, unit, nOut, coeffLocs, degrees, product, beQuiet, c2030Correction, saveData)

    for iCoeff = 1:numel(degrees)
        coeffs(:, iCoeff) = convertgravity(coeffs(:, iCoeff), 'SD', unit, ...
            "InputFormat", 'L', "L", degrees(iCoeff));
        coeffStds(:, iCoeff) = convertgravity(coeffStds(:, iCoeff), 'SD', unit, ...
            "InputFormat", 'L', "L", degrees(iCoeff));
    end

    if ~isempty(timelim)
        isTimeRange = dates >= timelim(1) & dates <= timelim(2);
        dates = dates(isTimeRange);
        coeffs = coeffs(isTimeRange, :);
        coeffStds = coeffStds(isTimeRange, :);
    end

    if nOut <= 3
        out = {coeffs, coeffStds, dates};
        return
    end

    rangeArgs = {};
    if ~isempty(timelim)
        rangeArgs = {'TimeRange', timelim};
    end
    [gracePlmt, ~, graceDates] = ulmo.grace.grace2plmt(product, unit, rangeArgs{:}, ...
        "Deg1Correction", false, "C2030Correction", c2030Correction, ...
        "SaveData", saveData, ...
        "OutputFormat", 'timefirst', "TimeFormat", 'datetime', ...
        "BeQuiet", beQuiet);

    [matched, dateIdx] = ismember(graceDates, dates);
    assert(all(matched), 'ULMO:MissingLowDegreeDates', ...
    'Joint coefficient estimates do not cover all GRACE dates.');

    for iCoeff = 1:size(coeffLocs, 1)
        gracePlmt(:, coeffLocs(iCoeff, 1), 2 + coeffLocs(iCoeff, 2)) = coeffs(dateIdx, iCoeff);
    end

    out = {coeffs, coeffStds, dates, gracePlmt, coeffLocs};

end

% Pack matching-bandwidth lmcosi fields into kernel order, with epochs in columns.
function coeffs = packcoeffs(plm, kernelOrder)
    coeffs = plm(:, 3:4, :);
    coeffs = reshape(coeffs, [], size(plm, 3));
    coeffs = coeffs(kernelOrder, :);
end

% Just put the coeffs back
function plm = putcoeffs(plm, coeffs, coeffLocs)
    nCoeffs = size(coeffLocs, 1);

    if isscalar(coeffs)
        coeffs = repmat(coeffs, [nCoeffs, 1]);
    end

    for iCoeff = 1:nCoeffs
        plm(coeffLocs(iCoeff, 1), 2 + coeffLocs(iCoeff, 2), :) = coeffs(iCoeff, :);
    end

end
