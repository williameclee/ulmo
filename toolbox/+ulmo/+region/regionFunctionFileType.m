%% REGIONFUNCTIONFILETYPE - Returns the MATLAB file type for a named region function.
function fileType = regionFunctionFileType(name)
    % A qualified function must be checked by its resolved file path.
    file = which(ulmo.region.regionFunctionName(name));
    fileType = exist(file, 'file');
end
