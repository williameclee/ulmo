%% INTERPTEMPORAL - Interpolates a gridded time series at a fixed time step.
%
% Syntax
%   [grid, time] = INTERPTEMPORAL(inTime, inGrid, timeStep, intpMthd)
%   [grid, time] = INTERPTEMPORAL(__, "Name", value)
%
% Input arguments
%   inTime - Time stamps of the input grid
%   inGrid - 3D numeric array with the first two dimensions corresponding to
%       spatial dimensions and the third dimension corresponding to time
%       Size: (nX, nY, nTime)
%   timeStep - Step size of the output time.
%       The first output time is anchored to the first native sample.
%   intpMthd (optional) - Interpolation method passed to INTERP1.
%       For pchip, spline and makima, series with fewer than two defined
%       samples retain only their native observations at matching output times.
%       Default method: "linear".
%   TimeRange (name-value) - Time range to interpolate to.
%       If left empty, will interpolate to the full range of input time.
%       Default range: none.
%   BeQuiet (name-value) - Whether to suppress progress messages
%
% Last modified
%   2026/12/18, En-Chi Lee (williameclee@arizona.edu)

function [grid, time] = interptemporal(inTime, inGrid, timeStep, intpMthd, options)

    arguments (Input)
        inTime (:, 1) {mustBeA(inTime, {'datetime', 'numeric'}), mustBeNonempty}
        inGrid (:, :, :) {mustBeNumeric}
        timeStep {mustBeTimeStep, mustBeNonempty, mustBeA(timeStep, {'numeric', 'duration'})}
        intpMthd (1, 1) string = "linear"
        options.TimeRange {mustBeTimeRange} = []
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) cell = {}
    end

    if size(inGrid, 3) ~= numel(inTime)
        error('ULMO:interpTemporal:DimensionMismatch', ...
        'The grid''s time dimension must match the number of time stamps.');
    end

    if intpMthd == "mean"
        error('ULMO:interpTemporal:InvalidMethod', ...
            'Specify ''mean'' in the product reader for temporal averaging.');
    end

    callChain = [options.CallChain, {mfilename}];

    if ~options.BeQuiet
        t = tic;
        templine = 'this may take a while...';
        fprintf('[ULMO>%s] Interpolating temporally, %s\n', ...
            callchaintext(callChain), templine);
    end

    limits = options.TimeRange;

    if isdatetime(inTime)

        if isnumeric(timeStep)
            timeStep = days(timeStep);
        end

        if isnumeric(limits)
            limits = datetime(limits, 'ConvertFrom', 'datenum');
        end

    else

        if isduration(timeStep)
            timeStep = days(timeStep);
        end

        if isdatetime(limits)
            limits = datenum(limits); %#ok<DATNM>
        end

    end

    if mean(diff(inTime)) > timeStep
        warning('ULMO:interpTemporal:InterpolationStepTooSmall', ...
            'The interpolation time step (%s) is smaller than the mean data resolution (%s)', ...
            string(timeStep), string(mean(diff(inTime))));
    end

    time = inTime(1):timeStep:inTime(end);

    if ~isempty(limits)
        time = time(time >= limits(1) & time <= limits(2));
    end

    if isempty(time)
        grid = inGrid(:, :, []);
    elseif isequal(inTime(:), time(:))
        grid = inGrid;
    else
        inGridFlat = reshape(inGrid, [], numel(inTime)).';

        if ismember(intpMthd, ["pchip", "spline", "makima", "pch", "spl", "mak"])
            % These methods discard NaNs and error on series with fewer than
            % two remaining samples. Such series have no values to interpolate.
            canInterpolate = sum(~isnan(inGridFlat), 1) >= 2;
            grid = nan(numel(time), size(inGridFlat, 2), 'like', inGridFlat);

            if any(canInterpolate)
                interpolated = interp1(inTime, inGridFlat(:, canInterpolate), time, intpMthd);
                grid(:, canInterpolate) = reshape(interpolated, numel(time), []);
            end

            [onNative, nativeRows] = ismember(time, inTime);
            grid(onNative, ~canInterpolate) = inGridFlat(nativeRows(onNative), ~canInterpolate);
        else
            grid = interp1(inTime, inGridFlat, time, intpMthd);
        end

        grid = reshape(grid.', [size(inGrid, 1:2), numel(time)]);
    end

    if ~options.BeQuiet
        fprintf(repmat('\b', 1, length(templine) + 1));
        fprintf('took %.1f seconds.\n', toc(t));
    end

end
