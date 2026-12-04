%% GETGRACEFOLDERPATH - Returns the path to a folder under the GRACE data root.
% Uses GRACEDATA when set and IFILES/GRACE otherwise.
%
% Syntax
%   folder = getGraceFolderPath(subfolder)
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

function folder = getGraceFolderPath(subfolder, options)

    arguments (Input)
        subfolder (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
        options.EnsureExists (1, 1) logical = false
    end

    arguments (Output)
        folder (1, 1) string
    end

    root = getenv('GRACEDATA');

    if isempty(root)
        root = fullfile(getenv('IFILES'), 'GRACE');
    end

    folder = fullfile(root, subfolder);

    if options.EnsureExists && ~isfolder(folder)
        mkdir(folder);
    end

end
