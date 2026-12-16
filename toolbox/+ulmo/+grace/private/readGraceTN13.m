%% READGRACETN13 - Reads degree-1 Stokes coefficients and standard deviations from a GRACE TN13 file.
%
% Syntax
%   [tn13, tn13Std, time] = readGraceTN13(inPath)
%
% Input arguments
%   inPath - Path to a local TN13 text file.
%
% Output arguments
%   tn13 - Degree 0 and 1 Stokes coefficients.
%       Size: (nEpochs, 2, 4) in time-first lmcosi format.
%   tn13Std - Standard deviation of degree 0 and 1 Stokes coefficients.
%       Size: (nEpochs, 2, 4) in the same layout as tn13.
%   time - Distinct epoch midpoints in ascending order.
%       Size: (nEpochs, 1).
%
% See also
%   DOWNLOADGRACETN13, ulmo.grace.gracedeg1
%
% Last modified
%   2026/12/13, En-Chi Lee (williameclee@gmail.com)

function [tn13, tn13Std, time] = readGraceTN13(inPath)

    arguments (Input)
        inPath (1, 1) string {mustBeFile}
    end

    arguments (Output)
        tn13 (:, 2, 4) double
        tn13Std (:, 2, 4) double
        time (:, 1) datetime
    end

    headerEnd = 'end of header ===============================================================================';
    sections = strsplit(fileread(inPath), headerEnd);
    records = textscan(sections{2}, '%s%d%d%f%f%f%f%s%s%d');
    tn13Shmode = [double(records{2}), double(records{3}), records{4:7}];

    timeBounds = [datetime(records{8}, 'InputFormat', 'yyyyMMdd.hhmm', 'Format', 'yyyy/MM/dd hh:mm'), ...
                      datetime(records{9}, 'InputFormat', 'yyyyMMdd.hhmm', 'Format', 'yyyy/MM/dd hh:mm')];
    [time, ~, epochIdxs] = unique(mean(timeBounds, 2), 'sorted');

    tn13 = zeros(numel(time), 2, 4);
    tn13Std = zeros(numel(time), 2, 4);

    for iRecord = 1:size(tn13Shmode, 1)
        iEpoch = epochIdxs(iRecord);
        iOrder = tn13Shmode(iRecord, 2) + 1;
        tn13(iEpoch, iOrder, :) = tn13Shmode(iRecord, 1:4);
        tn13Std(iEpoch, iOrder, :) = tn13Shmode(iRecord, [1, 2, 5, 6]);
    end

end
