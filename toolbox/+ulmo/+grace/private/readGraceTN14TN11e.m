%% READGRACETN14TN11E - Reads satellite laser ranging estimates of C20 and C30 from GSFC TN14 or CSR TN11e.
%
% Syntax
%   [c2030data, c2030std, dates] = readGraceTN14TN11e(inPath)
%
% Input arguments
%   inPath - Path to a local TN14 or TN11e text file.
%
% Output arguments
%   c2030data - Full normalised C20 and C30 from columns 3 and 6, in published row order.
%       Size: (nEpochs, 2).
%   c2030std - Standard deviations of C20 and C30, in coefficient units.
%       Columns 5 and 8 give these values in units of 1e-10.
%       Size: (nEpochs, 2).
%   dates - Midpoints of the Modified Julian Day bounds in columns 1 and 9.
%       Size: (nEpochs, 1) datetime column.
%
% See also
%   ulmo.grace.gracedeg2, DOWNLOADGRACETN14, DOWNLOADGRACETN11E
%
% Last modified
%   2026/12/10, En-Chi Lee (williameclee@gmail.com)

function [c2030data, c2030std, dates] = readGraceTN14TN11e(inPath)

    arguments (Input)
        inPath (1, 1) string {mustBeFile}
    end

    arguments (Output)
        c2030data (:, 2) double
        c2030std (:, 2) double
        dates (:, 1) datetime
    end

    raw = fileread(inPath);
    headerEnd = regexp(raw, '^[ \t]*Product:[ \t]*\r?$', 'lineanchors', 'end', 'once');
    if isempty(headerEnd)
        error('ULMO:readGraceTN14TN11e:MissingProduct', 'Missing Product: line in %s.', inPath);
    end

    fields = textscan(raw(headerEnd + 1:end), repmat('%f', 1, 10), 'ReturnOnError', false);
    c2030data = [fields{3}, fields{6}];
    c2030std = [fields{5}, fields{8}] * 1e-10;
    bounds = datetime([fields{1}, fields{9}], 'ConvertFrom', 'modifiedjuliandate', 'Format', 'yyyy/MM/dd hh:mm');
    dates = mean(bounds, 2);
end
