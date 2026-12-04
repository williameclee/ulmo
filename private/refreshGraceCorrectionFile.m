%% REFRESHGRACECORRECTIONFILE - Refreshes an RL06 correction or uses an available local file.
%
% Syntax
%   path = refreshGraceCorrectionFile(path, release, download, reader)
%
% Input arguments
%   path - Local correction file path. An empty path indicates first use.
%   release - GRACE release label: 'RL04', 'RL05' or 'RL06'.
%   download - Function handle that takes no inputs and returns the downloaded file path.
%   reader - Calling reader's name for a missing legacy file error.
%
% Output arguments
%   path - String scalar containing the path to the text file to read. For RL04 and RL05 this is the local
%       file. For RL06 the reader can reuse a local file if the download fails.
%
% See also
%   GRACEDEG1, GRACEDEG2
%
% Created by
%   2026/12/04, En-Chi Lee (williameclee@gmail.com)

function path = refreshGraceCorrectionFile(path, release, download, reader)

    arguments (Input)
        path (1, 1) string
        release (1, 1) string {mustBeMember(release, ["RL04", "RL05", "RL06"])}
        download (1, 1) function_handle
        reader (1, 1) string {mustBeNonzeroLengthText}
    end

    arguments (Output)
        path (1, 1) string {mustBeNonmissing, mustBeNonzeroLengthText}
    end

    if release ~= "RL06"
        if ~isfile(path)
            error(upper(reader) + ":RemoteDataNotAvailable", ...
                'Remote data for %s are unavailable. Expected local file %s.', release, path);
        end
        return
    end

    try
        path = download();
    catch exception
        % Readers can still process the previous complete file after a failed transfer.
        if ~isfile(path)
            rethrow(exception)
        end
    end
end
