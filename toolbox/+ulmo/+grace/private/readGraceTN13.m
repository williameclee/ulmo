%% READGRACETN13 - Reads degree-1 Stokes coefficients and standard deviations from a GRACE TN13 file.
%
% Syntax
%   [deg1Plmt, deg1StdPlmt, dates] = readGraceTN13(inPath)
%
% Input arguments
%   inPath - Path to a local TN13 text file.
%
% Output arguments
%   deg1Plmt - Degree, order, cosine and sine coefficients for orders 0 and 1.
%       Size: (nEpochs, 2, 4) in epoch, order and field order.
%   deg1StdPlmt - Degree, order and the published cosine and sine standard deviations.
%       Size: (nEpochs, 2, 4) in the same layout as deg1Plmt.
%       An absent order has a zero row in both arrays.
%   dates - Distinct epoch midpoints in ascending order.
%       Size: (nEpochs, 1) datetime column.
%
% See also
%   DOWNLOADGRACETN13, ulmo.grace.gracedeg1
%
% Last modified
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)

function [deg1Plmt, deg1StdPlmt, dates] = readGraceTN13(inPath)

    arguments (Input)
        inPath (1, 1) string {mustBeFile}
    end

    arguments (Output)
        deg1Plmt (:, 2, 4) double
        deg1StdPlmt (:, 2, 4) double
        dates (:, 1) datetime
    end

    headerEnd = 'end of header ===============================================================================';
    sections = strsplit(fileread(inPath), headerEnd);
    records = textscan(sections{2}, '%s%d%d%f%f%f%f%s%s%d');
    coefficients = [double(records{2}), double(records{3}), records{4:7}];

    startDates = datetime(records{8}, 'InputFormat', 'yyyyMMdd.hhmm', 'Format', 'yyyy/MM/dd hh:mm');
    endDates = datetime(records{9}, 'InputFormat', 'yyyyMMdd.hhmm', 'Format', 'yyyy/MM/dd hh:mm');
    [dates, ~, epochIndices] = unique(mean([startDates, endDates], 2), 'sorted');

    deg1Plmt = zeros(numel(dates), 2, 4);
    deg1StdPlmt = zeros(numel(dates), 2, 4);
    for iRecord = 1:size(coefficients, 1)
        iEpoch = epochIndices(iRecord);
        iOrder = coefficients(iRecord, 2) + 1;
        deg1Plmt(iEpoch, iOrder, :) = coefficients(iRecord, 1:4);
        deg1StdPlmt(iEpoch, iOrder, :) = coefficients(iRecord, [1, 2, 5, 6]);
    end
end
