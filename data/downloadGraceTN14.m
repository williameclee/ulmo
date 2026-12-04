%% DOWNLOADGRACETN14 - Downloads the GSFC C20 and C30 series.
%
% Syntax
%   path = downloadGraceTN14()
%   path = downloadGraceTN14(Name=Value)
%
% Input arguments
%   BeQuiet (name-value) - Whether to suppress the download message.
%       Default setting: false.
%   CallChain (name-value) - Caller names for the progress message, in call order.
%       Data type: string vector.
%       Default call chain: strings(1, 0).
%
% Output arguments
%   path - String scalar containing the downloaded file's local path.
%       Destination: Degree2 under GRACEDATA, or under IFILES/GRACE when GRACEDATA is unset.
%
% Output file content
%   TN-14_C30_C20_GSFC_SLR.txt - Published satellite laser ranging estimates by epoch.
%       Columns 3 and 6 give C20 and C30. Columns 5 and 8 give their standard
%       deviations in units of 1e-10. Columns 1 and 9 give the epoch bounds in Modified Julian Days.
%
% Data sources
%   GSFC TN14 at PO.DAAC.
%   https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt
%
% See also
%   GRACEDEG2, DOWNLOADGRACETN11E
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
        options.BeQuiet, [options.CallChain, string(mfilename)]);
end
