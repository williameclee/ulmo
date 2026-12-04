%% REFRESHGRACECORRECTIONFILE - Refreshes an RL06 correction or uses an available local file.
function path = refreshGraceCorrectionFile(path, release, download, reader)
    if ~strcmp(release, 'RL06')
        if ~isfile(path)
            error([upper(reader), ':RemoteDataNotAvailable'], ...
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
