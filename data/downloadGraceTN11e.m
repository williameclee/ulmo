%% DOWNLOADGRACETN11E - Downloads the CSR C20 and C30 series.
%
% Syntax
%   path = downloadGraceTN11e()
%   path = downloadGraceTN11e(BeQuiet=true)
%
% Input arguments
%   BeQuiet - Whether to suppress the download message. Default is false.
%   CallChain - Cell array of caller names for progress messages. Default is {}.
%
% Output arguments
%   path - Full path to the published text file in Degree2 under GRACEDATA
%       or, when unset, under IFILES/GRACE. Each call refreshes the file from UT/CSR.
%
% See also
%   DOWNLOADGRACETN14
function path = downloadGraceTN11e(options)
    arguments (Input)
        options.BeQuiet (1, 1) logical = false
        options.CallChain cell = {}
    end
    arguments (Output)
        path (1, :) char
    end

    url = 'https://ftp.csr.utexas.edu/pub/slr/TN11E/TN11E.txt';
    path = downloadGraceTextFile(url, 'Degree2', 'TN11e', ...
        options.BeQuiet, [options.CallChain(:)', {mfilename}]);
end
