%% DOWNLOADGRACETN14 - Downloads the GSFC C20 and C30 series.
%
% Syntax
%   path = downloadGraceTN14()
%   path = downloadGraceTN14(Name=Value)
%
% Input arguments
%   BeQuiet (name-value) - Whether to suppress the download message.
%       Default setting: false.
%
% Output arguments
%   path - Downloaded file's local path.
%
% Output file content
%   TN-14_C30_C20_GSFC_SLR.txt - Published satellite laser ranging estimates by epoch.
%       Columns 3 and 6 give C20 and C30. Columns 5 and 8 give their standard
%       deviations in units of 1e-10. Columns 1 and 9 give the epoch bounds in Modified Julian Days.
%
% Data sources
%   https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt
%
% See also
%   ulmo.grace.gracedeg2, DOWNLOADGRACETN11E
%
% Created by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)

function path = downloadGraceTN14(options)

    arguments (Input)
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) string {mustBeNonmissing} = strings(1, 0)
    end

    arguments (Output)
        path (1, 1) string
    end

    url = "https://archive.podaac.earthdata.nasa.gov/" + ...
        "podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt";
    path = downloadGraceTextFile(url, 'Degree2', 'TN14', ...
        BeQuiet = options.BeQuiet, CallChain = [options.CallChain, string(mfilename('fullpath')) + ".m"]);
end
