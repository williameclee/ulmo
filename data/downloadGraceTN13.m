%% DOWNLOADGRACETN13 - Downloads the RL06 degree-1 geocentre motion series for a GRACE processing centre.
%
% Syntax
%   path = downloadGraceTN13()
%   path = downloadGraceTN13(centre)
%   path = downloadGraceTN13(centre, BeQuiet=true)
%
% Input arguments
%   centre (optional) - Processing centre, 'CSR' (default), 'GFZ' or 'JPL'.
%   BeQuiet - Whether to suppress the download message. Default is false.
%   CallChain - Cell array of caller names for progress messages. Default is {}.
%
% Output arguments
%   path - Full path to the published text file in Degree1 under GRACEDATA
%       or, when unset, under IFILES/GRACE. Each call refreshes the file from PO.DAAC.
%
% See also
%   GRACEDEG1, DOWNLOADGRACETN14
function path = downloadGraceTN13(centre, options)
    arguments (Input)
        centre {mustBeTextScalar} = 'CSR'
        options.BeQuiet (1, 1) logical = false
        options.CallChain cell = {}
    end
    arguments (Output)
        path (1, :) char
    end

    centre = validatestring(centre, {'CSR', 'GFZ', 'JPL'});
    release = 'RL0603';
    if strcmp(centre, 'JPL')
        release = 'RL0601';
    end
    name = sprintf('TN-13_GEOC_%s_%s.txt', centre, release);
    url = ['https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/', name];
    path = downloadGraceTextFile(url, 'Degree1', 'TN13', ...
        options.BeQuiet, [options.CallChain(:)', {mfilename}]);
end
