%% GETGRACEFOLDERPATH - Returns the path to a GRACE data folder.
% Uses GRACEDATA when set and IFILES/GRACE otherwise. For "raw" only,
% ORIGINALGRACEDATA specifies the complete raw data folder when set.
%
% Syntax
%   folder = getGraceFolderPath(subfolder)
%   folder = getGraceFolderPath("raw")
%   folder = getGraceFolderPath(subfolder, EnsureExists=true)
%
% Input arguments
%   subfolder - Folder name relative to the GRACE data root, such as "Degree1".
%   EnsureExists (name-value) - Whether to create the folder and missing parent folders.
%       Default setting: false.
%
% Output arguments
%   folder - String scalar containing the folder path.
%
% Created by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function folder = getGraceFolderPath(subfolder, options)

    arguments (Input)
        subfolder (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
        options.EnsureExists (1, 1) logical = false
    end

    arguments (Output)
        folder (1, 1) string
    end

    rawFolder = getenv('ORIGINALGRACEDATA');
    if subfolder == "raw" && ~isempty(rawFolder)
        folder = string(rawFolder);
    else
        root = getenv('GRACEDATA');
        if isempty(root)
            root = fullfile(getenv('IFILES'), 'GRACE');
        end
        folder = fullfile(root, subfolder);
    end

    if options.EnsureExists && ~isfolder(folder)
        mkdir(folder);
    end

end
