%% RESOLVEFILEID - Resolves a netCDF file path or open file ID for reading.
%
% Syntax
%   [id, closeFile] = resolveFileId(src)
%
% Input arguments
%   src - Path to a netCDF file or an open file ID from netcdf.open.
%
% Output arguments
%   id - Open file ID, or [] if the path does not exist.
%   closeFile - Cleanup object for a file opened here, or [] otherwise.
%       Keep this output until all reads are complete. The caller retains
%       responsibility for closing a file supplied by ID.
%
% Created by
%   2026/12/29, En-Chi Lee (williameclee@gmail.com)

function [id, closeFile] = resolveFileId(src)
closeFile = [];
if isnumeric(src)
    validateattributes(src, {'numeric'}, {'scalar', 'real', 'finite', 'integer'});
    id = src;
    return
end

mustBeTextScalar(src);
if ~isfile(src), id = []; return; end

id = netcdf.open(src, 'NOWRITE');
closeFile = onCleanup(@() netcdf.close(id));
end
