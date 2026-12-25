%% readGraceStokes - Reads Stokes coefficients from a GRACE text file.
%
% Syntax
%   [gsm, gsmStd] = readGraceStokes(dataPath)
%   [gsm, gsmStd, time, timeBounds, gravParam, eqRad] = ...
%       readGraceStokes(dataPath)
%
% Input arguments
%   dataPath - Path to a GSM, GSU, GAC or GAD text file with an RL05 SHM or RL06 YAML header.
%
% Output arguments
%   gsm - GSM Stokes coefficients.
%       Columns are degree, order, cosine coefficient and sine coefficient.
%   gsmStd - Standard deviations of the GSM coefficients.
%   time - Midpoint of each epoch.
%   timeBounds - Start and end times of the epoch.
%       Size: (1, 2).
%   gravParam - Earth's gravitational parameter from the header.
%       Unit: m^3/s^2.
%   eqRad - Mean equatorial radius from the header.
%       Unit: m.
%
% Notes
%   If the file starts at degree 2, the function inserts C00 = 1 and zeros
%   for the remaining degree 0 and 1 coefficients and their uncertainties.
%
% See also
%   ulmo.grace.grace2plmt, ulmo.grace.aod1b2plmt, ulmo.grace.graceepochs
%
% Created by
%   2025/05/20, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function [gsm, gsmStd, time, timeBounds, gravParam, eqRad] = readGraceStokes(...
    dataPath)

    arguments (Input)
        dataPath
    end

    arguments (Output)
        gsm (:, 4) double
        gsmStd (:, 4) double
        time (1, 1) datetime
        timeBounds (1, 2) datetime
        gravParam (1, 1) double
        eqRad (1, 1) double
    end

    %% Loading data
    if ~exist(dataPath, 'file')
        error('ULMO:readGraceStokes:FileNotFound', ...
            'File %s does not exist', dataPath)
    end

    % Extract the data from the file
    dataStr = fileread(dataPath);
    dataStart = regexp(dataStr, '(?m)^GRCOF2[ \t]', 'once');

    if isempty(dataStart)
        error('ULMO:readGraceStokes:InvalidFormat', ...
            'No GRCOF2 records found in %s', dataPath);
    end

    data = dataStr(dataStart:end);
    data = textscan(data, '%s%f%f%f%f%f%f%s%s%s');
    gsm = [data{2}, data{3}, data{4}, data{5}];

    % Sort the data
    [gsm, rowOrder] = sortrows(gsm, [1, 2], 'ascend');

    % Pad the degree 0 and 1 data (for JPL)
    padLowDegrees = gsm(1, 1) == 2;

    if padLowDegrees
        gsm = ...
            [[0, 0, 1, 0; 1, 0, 0, 0; 1, 1, 0, 0]; gsm];
    end

    %% Quality check
    assert(size(gsm, 1) == addmup(gsm(end, 1)), ...
        'ULMO:readGraceStokes:DataSizeNotMatch', ...
        'Size of the gravity field (%d) does not match the expectation (%d) for degree %d', ...
        size(gsm, 1), addmup(gsm(end, 1)), gsm(end, 1))

    if nargout < 2
        return
    end

    gsmStd = [data{2}, data{3}, data{6}, data{7}];
    gsmStd = gsmStd(rowOrder, :);

    if padLowDegrees
        gsmStd = ...
            [[0, 0, 0, 0; 1, 0, 0, 0; 1, 1, 0, 0]; gsmStd];
    end

    if nargout < 3
        return
    end

    %% Computing the dates
    startDate = datetime(data{8}{1}, ...
        "InputFormat", 'yyyyMMdd.HHmm', "Format", 'yyyy/MM/dd HH:mm');
    endDate = datetime(data{9}{1}, ...
        "InputFormat", 'yyyyMMdd.HHmm', "Format", 'yyyy/MM/dd HH:mm');
    timeBounds = [startDate, endDate];
    time = mean(timeBounds);

    if nargout <= 4
        return
    end

    %% Fetching the parameters
    header = dataStr(1:dataStart - 1);
    gravParam = parseGraceHeader(header, "earth_gravity_param");

    if nargout == 6
        eqRad = parseGraceHeader(header, "mean_equator_radius");
    end
end
