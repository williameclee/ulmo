%% READGRACETN14TN11E - Reads SLR estimates of C20 and C30 from GSFC TN14 or CSR TN11e.
%
% Syntax
%   [tn14, tn14Std, time] = readGraceTN14TN11e(inPath)
%
% Input arguments
%   inPath - Path to a local TN14 or TN11e text file.
%
% Output arguments
%   tn14 - C20 and C30 Stokes coefficients, in published row order.
%       Size: (nEpochs, 2).
%   tn14Std - Standard deviations of C20 and C30 Stokes coefficients.
%       Size: (nEpochs, 2).
%   time - Midpoints of the solution epochs.
%       Size: (nEpochs, 1).
%
% See also
%   ulmo.grace.gracedeg2, DOWNLOADGRACETN14, DOWNLOADGRACETN11E
%
% Last modified
%   2026/12/13, En-Chi Lee (williameclee@gmail.com)

function [tn14, tn14Std, time] = readGraceTN14TN11e(inPath)

    arguments (Input)
        inPath (1, 1) string {mustBeFile}
    end

    arguments (Output)
        tn14 (:, 2) double
        tn14Std (:, 2) double
        time (:, 1) datetime
    end

    raw = fileread(inPath);
    headerEnd = regexp(raw, '^[ \t]*Product:[ \t]*\r?$', 'lineanchors', 'end', 'once');

    if isempty(headerEnd)
        error('ULMO:readGraceTN14TN11e:MissingProduct', 'Missing Product: line in %s.', inPath);
    end

    fields = textscan(raw(headerEnd + 1:end), repmat('%f', 1, 10), 'ReturnOnError', false);
    tn14 = [fields{3}, fields{6}];
    tn14Std = [fields{5}, fields{8}] * 1e-10;
    timeBounds = datetime([fields{1}, fields{9}], 'ConvertFrom', 'modifiedjuliandate', 'Format', 'yyyy/MM/dd hh:mm');
    time = mean(timeBounds, 2);
end
