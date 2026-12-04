%% DOWNLOADGRACETN14 - Downloads the GSFC C20 and C30 series.
%
% Syntax
%   path = downloadGraceTN14()
%   path = downloadGraceTN14(BeQuiet=true)
%
% Input arguments
%   BeQuiet - Whether to suppress the download message. Default is false.
%   CallChain - Cell array of caller names for progress messages. Default is {}.
%
% Output arguments
%   path - Full path to the published text file in Degree2 under GRACEDATA
%       or, when unset, under IFILES/GRACE. Each call refreshes the file from PO.DAAC.
%
% See also
%   GRACEDEG2, DOWNLOADGRACETN11E
function path = downloadGraceTN14(options)
    arguments (Input)
        options.BeQuiet (1, 1) logical = false
        options.CallChain cell = {}
    end
    arguments (Output)
        path (1, :) char
    end

    url = ['https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/', ...
        'TN-14_C30_C20_GSFC_SLR.txt'];
    path = downloadGraceTextFile(url, 'Degree2', 'TN14', ...
        options.BeQuiet, [options.CallChain(:)', {mfilename}]);
end
