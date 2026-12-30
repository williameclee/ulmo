%% LOADCORRECTEDGRACEDATA - Loads dimensionless GRACE Stokes coefficients for seismic fitting.
% Applies the selected low-degree corrections and optionally subtracts GLDAS
% before projection onto an epicentral cap. Returns all actual GRACE epochs.
%
% Syntax
%   [timeBound, ~, earthRadius] = ulmo.grace.graceepochs(product, FillGaps = false)
%   time = mean(timeBound, 2)
%   [gsm, isAvailable] = ulmo.seismic.processing.loadCorrectedGraceData( ...
%       product, L, time, timeBound, earthRadius)
%   [gsm, isAvailable] = ulmo.seismic.processing.loadCorrectedGraceData( ...
%       product, L, time, timeBound, earthRadius, RemoveGLDAS = true)
%
% Input arguments
%   product - GRACE source as {centre, release, source degree}.
%   L - Maximum spherical harmonic degree, from 2 to the source degree.
%   time - Midpoints of all actual GRACE epochs for the product.
%       Size: (nTime, 1).
%   timeBound - Start and end of each GRACE epoch.
%       Size: (nTime, 2).
%   earthRadius - Equatorial radius from the GRACE source files.
%       Unit: m.
%   RemoveGLDAS (name-value) - Whether to subtract the total GLDAS Noah 2.1
%       surface load at the nearest CSR midpoint inside each GRACE epoch.
%       Default flag: false.
%   Deg1Correction (name-value) - Whether to apply the degree-1 replacement.
%       Default flag: GRACE release default.
%   C2030Correction (name-value) - SLR series for C20 and C30.
%       Specify "TN14", "TN11e" or "none".
%       Default series: "TN14" for RL06 and "none" for RL05.
%   RecomputeDegree1 (name-value) - GRACE low-degree recomputation options.
%       Supply a logical flag, a GIA model name as a character vector or
%       a nonempty cell array of solver arguments.
%       Default option: false.
%   SaveData (name-value) - Whether to save upstream data.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default flag: false.
%
% Output arguments
%   gsm - Dimensionless Stokes coefficients in signed order, one column
%       per GRACE epoch. Degrees 0 and 1 are zero.
%       Size: ((L+1)^2, nTime).
%   isAvailable - Whether each observation is available for fitting.
%       Size: (nTime, 1).
%
% Notes
%   If all GLDAS coefficients at degrees 2 through L are NaN for a matched
%   epoch, those rows of gsm remain NaN and isAvailable is false. Partial
%   fields and unmatched epochs raise an error.
%
% See also
%   ulmo.seismic.grace2seismic, ulmo.slepian.glmalpha,
%   ulmo.grace.graceepochs, ulmo.grace.grace2plmt, ulmo.hydrology.gldas2plmt
%
% Created by
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function [gsm, isAvailable] = loadCorrectedGraceData(product, L, time, timeBound, earthRadius, options)
arguments (Input)
    product (1, 1) ulmo.grace.GRACESHProduct
    L (1, 1) double {mustBeFinite, mustBeInteger, mustBeGreaterThanOrEqual(L, 2)}
    time (:, 1) datetime
    timeBound (:, 2) datetime
    earthRadius (1, 1) double
    options.RemoveGLDAS (1, 1) logical = false
    options.Deg1Correction (1, 1) logical
    options.C2030Correction (1, 1) string {mustBeMember(options.C2030Correction, ["TN14", "TN11e", "none"])}
    options.RecomputeDegree1 {mustBeGraceRecomputation} = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) logical = false
    options.CallChain cell {mustBeNonempty} = {'ulmo.seismic.processing.loadCorrectedGraceData'}
end

assert(L <= product.Degree, ...
    'ULMO:loadCorrectedGraceData:InvalidBandwidth', ...
    'L must not exceed the GRACE product degree.');
corrs = gracecorrections(product.Release, options);

% Load GRACE data
[gsmShlmcs, ~, expTimes] = ulmo.grace.grace2plmt(product, "GRAV", ...
    OutputFormat = "traditional", TimeFormat = "datetime", ...
    Deg1Correction = corrs.Deg1Correction, ...
    C2030Correction = corrs.C2030Correction, ...
    RecomputeDegree1 = options.RecomputeDegree1, ...
    ForceNew = false, SaveData = options.SaveData, ...
    BeQuiet = options.BeQuiet, CallChain = options.CallChain);
% Check the timestamps
[matched, locs] = ismember(time, expTimes);
assert(all(matched) && numel(expTimes) == numel(time), ...
    'ULMO:loadCorrectedGraceData:InvalidTime', ...
    'GRACE coefficients must match every actual solution window.');
nRows = addmup(L);
assert(size(gsmShlmcs, 1) >= nRows, ...
    'ULMO:loadCorrectedGraceData:InvalidBandwidth', ...
    'The loaded GRACE record does not cover L.');

gsm = ulmo.sh.shlmcs2shmode(gsmShlmcs(1:nRows, :, locs), DimensionOrder = "timelast");

[~, shDegree] = addmout(L);
fittedModes = shDegree >= 2;
assert(all(isfinite(gsm(fittedModes, :)), 'all'), ...
    'ULMO:loadCorrectedGraceData:MissingCoefficients', ...
    'GRACE degrees 2:L must be finite at every observation.');

% Load GLDAS data
if options.RemoveGLDAS
    [gldasShlmcs, gldasTime] = ulmo.hydrology.gldas2plmt("NOAH21", L, ...
        TimeStep = "GRACE", Component = "total", Quantity = "GRAV", ...
        EquatorRadius = earthRadius, LoveNumSource = "ISSM", ...
        OutputFormat = "traditional", ...
        ForceNew = false, SaveData = options.SaveData, ...
        BeQuiet = options.BeQuiet, CallChain = options.CallChain);
    % Each actual GRACE epoch must use a distinct CSR midpoint in time order.
    idx = ulmo.time.matchEpochs(timeBound, gldasTime);
    assert(all(idx > 0) && all(diff(idx) > 0), ...
        'ULMO:loadCorrectedGraceData:InvalidGldasCoverage', ...
        'Each GRACE window needs a distinct GLDAS midpoint.');
    gldas = ulmo.sh.shlmcs2shmode(gldasShlmcs(:, :, idx), DimensionOrder = "timelast");
    % Keep missing fields as NaN so fittimeseries skips them in every Slepian mode.
    isAvailable = ~all(isnan(gldas(fittedModes, :)), 1).';
    assert(all(isfinite(gldas(fittedModes, isAvailable)), 'all'), ...
        'ULMO:loadCorrectedGraceData:InvalidGldasCoverage', ...
        'GLDAS degrees 2:L must be all finite or all NaN at each observation.');

    gsm = gsm - gldas;
else
    isAvailable = true(size(time));
end

gsm(~fittedModes, :) = 0;
end
