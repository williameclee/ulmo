%% DOWNLOADGRACETEXTFILE - Replaces a local technical note after its download succeeds.
%
% Syntax
%   path = downloadGraceTextFile(url, subfolder, product)
%   path = downloadGraceTextFile(__, Name=Value)
%
% Input arguments
%   url - URL of the published text file.
%   subfolder - Destination folder relative to the GRACE data root.
%   product (optional) - Technical-note name for the progress message.
%   BeQuiet (name-value) - Whether to suppress the progress message.
%
% Output arguments
%   path - Downloaded file's local path.
%
% Created by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function path = downloadGraceTextFile(url, subfolder, product, options)

    arguments (Input)
        url (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
        subfolder (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
        product (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText} = "data"
        options.BeQuiet (1, 1) logical = false;
        options.CallChain (1, :) string {mustBeNonmissing} = strings(1, 0);
    end

    arguments (Output)
        path (1, 1) string
    end

    folder = getGraceFolderPath(subfolder, EnsureExists = true);

    [~, name, ext] = fileparts(url);
    path = fullfile(folder, name + ext);

    if ~options.BeQuiet
        fprintf('[ULMO>%s] Downloading %s to %s.\n', ...
            ulmo.util.formatCallChain([options.CallChain, string(mfilename('fullpath')) + ".m"]), product, path);
    end

    tmp = tempname(folder) + ext;
    cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmp));
    websave(tmp, url);
    movefile(tmp, path, 'f');
end
