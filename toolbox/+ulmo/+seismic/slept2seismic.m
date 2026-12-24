%% SLEPT2SEISMIC - Estimates coseismic steps in a supplied Slepian basis.
% Fits all events jointly with a polynomial and periodic background in each
% mode. Each output row gives the change at one event in input order.
%
% Syntax
%   [step, stepStd] = ulmo.seismic.slept2seismic(slept, time, eventTime)
%   [step, stepStd] = ulmo.seismic.slept2seismic(slept, time, eventTime, stdSlept)
%   [step, stepStd] = ulmo.seismic.slept2seismic(__, "Name", Value)
%
% Input arguments
%   slept - Slepian coefficients for J retained modes.
%       Size: (nTime, J).
%   time - Observation times as datetime values or MATLAB serial date numbers.
%       Size: (nTime, 1) or (1, nTime).
%   eventTime - Step onsets as datetime values or MATLAB serial date numbers.
%       Size: (nEvents, 1) or (1, nEvents).
%   stdSlept (optional) - Observation standard deviations for relative weighting.
%       Supply one column shared by all modes or one column per mode.
%       Size: [], (nTime, 1) or (nTime, J).
%       Unit: same as slept.
%       Default value: [] for ordinary least squares.
%   PolynomialDegree (name-value) - Degree of the background polynomial.
%       Default degree: 2.
%   Periods (name-value) - Harmonic periods of the background signal.
%       Supply durations or numeric values in years. Use [] to omit harmonics.
%       Default periods: years([1, 0.5]), annual and semiannual.
%   FitRange (name-value) - Inclusive interval selecting observations to fit.
%       Supply datetime values or MATLAB serial date numbers.
%       Size: (1, 2).
%       Default interval: earliest to latest nonmissing observation time.
%
% Output arguments
%   step - Signed step amplitudes for each event and mode.
%       Size: (nEvents, J).
%       Unit: same as slept.
%   stepStd - Standard errors of the step amplitudes from the joint fit.
%       Size: (nEvents, J).
%       Unit: same as slept.
%
% See also
%   fittimeseries
%
% Created by
%   2026/11/12, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/24, En-Chi Lee (williameclee@gmail.com)

function [step, stepStd] = slept2seismic(slept, time, eventTime, stdSlept, options)

arguments (Input)
    slept (:, :) {mustBeNumeric, mustBeReal, mustBeNonempty}
    time (:, 1) {mustBeA(time, {'numeric', 'datetime'}), mustBeNonempty}
    eventTime (1, :) {mustBeA(eventTime, {'numeric', 'datetime'}), mustBeNonempty}
    stdSlept (:, :) {mustBeNumeric, mustBeReal} = []
    options.PolynomialDegree (1, 1) double {mustBeInteger, mustBeNonnegative, mustBeFinite} = 2
    options.Periods (1, :) {mustBeA(options.Periods, {'numeric', 'duration'})} = years([1, 0.5])
    options.FitRange (1, 2) {mustBeTimeRange} = ...
        [min(time, [], 'omitmissing'), max(time, [], 'omitmissing')]
end

assert(size(slept, 1) == numel(time), 'ULMO:slept2seismic:SizeMismatch', ...
    'slept must have one row per observation time.');
assert(isempty(stdSlept) || isequal(size(stdSlept), size(time)) || isequal(size(stdSlept), size(slept)), ...
    'ULMO:slept2seismic:SizeMismatch', ...
    'stdSlept must be empty, a column shared by all modes, or the same size as slept.');

time = convertTime(time);
eventTime = convertTime(eventTime);
fitRange = convertTime(options.FitRange);

[~, ~, ~, ~, ~, ~, step, stepStd] = fittimeseries( ...
    time, slept, stdSlept, options.PolynomialDegree, options.Periods, ...
    JumpTimes = eventTime, FitRange = fitRange);
end

function time = convertTime(time)
if isnumeric(time)
    mustBeReal(time);
    time = datetime(double(time), 'ConvertFrom', 'datenum');
end
end
