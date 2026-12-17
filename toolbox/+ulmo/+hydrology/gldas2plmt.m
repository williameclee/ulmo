%% GLDAS2PLMT - Computes spherical harmonic coefficients from native GLDAS grids.
%
% Syntax
%   [gldasPlmt, time] = ulmo.hydrology.gldas2plmt(product, Lmax)
%   [gldasPlmt, time] = ulmo.hydrology.gldas2plmt(product, Lmax, timeRange)
%   [gldasPlmt, time] = ulmo.hydrology.gldas2plmt(__, "Name", value)
%
% Input arguments
%   product - GLDAS product identifier, "NOAH21" for monthly 1-degree Noah 2.1.
%   Lmax - Maximum spherical harmonic degree, an integer from 0 to 179.
%   timeRange (optional) - Inclusive datetime or datenum limits on output midpoints.
%       Default range: [] (full record).
%   TimeStep (name-value) - "GRACE" for CSR RL06 degree-60 epochs including
%       synthetic gaps, [] or "midmonth" for native months, or a positive
%       number of days or duration for fixed steps.
%       Default schedule: "GRACE".
%   Interpolation (name-value) - "linear" or "mean" for fixed steps.
%       Default method: "linear".
%   Component (name-value) - "soil", "canopy", "snow" or "total" for their sum.
%       Default component: "total".
%   Quantity (name-value) - "load" for surface load in kg/m^2, "geoid" for
%       geoid height in metres or "stokes" for dimensionless Stokes coefficients.
%       Default quantity: "load".
%   RemoveDegreeZero (name-value) - Whether to set the degree-zero coefficients
%       to zero for covered epochs.
%       Default flag: true.
%   LoveNumSource (name-value) - Source of loading Love numbers for conversion.
%       Default source: "ISSM".
%   EquatorRadius (name-value) - Reference equatorial radius for Stokes coefficients.
%       Unit: m.
%       Default radius: 6371e3.
%   OutputFormat (name-value) - "timefirst" or "traditional".
%       Default layout: "timefirst".
%   ForceNew (name-value) - Whether to recompute the grids.
%       Default flag: false.
%   SaveData (name-value) - Whether to save the processed grids.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress grid reader messages. Use
%       false for all messages, 0.5 for cache reads and writes, or true for none.
%       Default level: 0.5.
%   CallChain (name-value) - Calling function names for diagnostic messages.
%       Default chain: {}.
%
% Output arguments
%   gldasPlmt - Degree, order, cosine and sine coefficients for each epoch.
%       Size: (nTimes, addmup(Lmax), 4) for "timefirst" or
%       (addmup(Lmax), 4, nTimes) for "traditional".
%   time - Column of datetime values returned by ulmo.hydrology.gldas2lonlatt.
%
% Notes
%   The grid reader processes time and caches the grids before the transform.
%   Masked cells and latitudes south of 60°S contribute zero. An all-NaN
%   epoch retains its time, degree and order labels, and NaN coefficients.
%
% See also
%   ulmo.hydrology.gldas2lonlatt, convertgravity, lovenumber

function [gldasPlmt, time] = gldas2plmt(product, Lmax, timeRange, options)

arguments (Input)
    product (1, 1) ulmo.hydrology.GLDASProduct
    Lmax (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeLessThan(Lmax, 180)}
    timeRange {mustBeTimeRange} = []
    options.TimeStep {mustBeTimeStep} = "GRACE"
    options.Interpolation (1, 1) string ...
        {mustBeMember(options.Interpolation, ["linear", "mean"])} = "linear"
    options.Component (1, 1) string ...
        {mustBeMember(options.Component, ["total", "soil", "canopy", "snow"])} = "total"
    options.Quantity (1, 1) string {mustBeMember(options.Quantity, ["load", "geoid", "stokes"])} = "load"
    options.RemoveDegreeZero (1, 1) logical = true
    options.LoveNumSource (1, 1) string = "ISSM"
    options.EquatorRadius (1, 1) double {mustBeFinite, mustBePositive} = 6371e3
    options.OutputFormat (1, 1) string ...
        {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
    options.ForceNew (1, 1) logical = false
    options.SaveData (1, 1) logical = true
    options.BeQuiet (1, 1) {mustBeNumericOrLogical} = 0.5
    options.CallChain cell = {}
end

callChain = [options.CallChain, {'ulmo.hydrology.gldas2plmt'}];
[gldas, ~, time, lon, lat] = ulmo.hydrology.gldas2lonlatt(product, timeRange, ...
    TimeStep = options.TimeStep, Interpolation = options.Interpolation, ...
    Component = options.Component, OutputFormat = "ndgrid", ...
    ForceNew = options.ForceNew, SaveData = options.SaveData, ...
    BeQuiet = options.BeQuiet, CallChain = callChain);
gldasPlmt = transformGldas(gldas, lon, lat, Lmax);

covered = ~isnan(gldasPlmt(:, 1, 3));
if options.RemoveDegreeZero
    gldasPlmt(covered, 1, 3:4) = 0;
end

if options.Quantity ~= "load" && any(covered)
    outQty = "POT";
    if options.Quantity == "stokes"
        outQty = "GRAV";
    end
    % Use four columns so lovenumber receives a single vector of degrees.
    shlmcs = convertgravity(reshape(gldasPlmt, [], 4), "SD", outQty, ...
        LoveNumSource = options.LoveNumSource, EquatorRadius = options.EquatorRadius);
    gldasPlmt = reshape(shlmcs, size(gldasPlmt));
end

if options.OutputFormat == "traditional"
    gldasPlmt = permute(gldasPlmt, [2, 3, 1]);
end
end
