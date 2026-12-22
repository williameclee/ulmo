%% CREATESHMODEVARIABLE - Defines a spherical harmonic variable for incremental writes.
%
% Syntax
%   ulmo.nc.createShmodeVariable(path, name)
%   ulmo.nc.createShmodeVariable(__, LongName = longName, Units = units)
%   ulmo.nc.createShmodeVariable(__, ChunkSize = [1024, 8], DeflateLevel = 4, Shuffle = true)
%
% Input arguments
%   path - NetCDF-4 file with the sh_mode and time coordinate variables.
%   name - Name of the data variable.
%   LongName (name-value) - Description of the field. Omit to skip long_name.
%   Units (name-value) - Physical units, or "1" for a dimensionless field.
%       Omit to skip the units attribute.
%   ChunkSize (name-value) - Number of modes and timestamps per chunk.
%       Default size: [] (netCDF default).
%   DeflateLevel (name-value) - Compression level from 0 to 9.
%       Default level: 0 (no compression).
%   Shuffle (name-value) - Whether to shuffle bytes before compression.
%       Default flag: false.
%
% Output file content
%   A variable with dimensions (time, sh_mode) in netCDF and
%   auxiliary coordinate variables sh_degree and sh_order.
%   Write a batch with ncwrite(path, name, values, [1, firstTime]).
%
% See also
%   ulmo.nc.writeShCoordinate, ulmo.nc.writeTimeCoordinate, ulmo.nc.writeShmodeVariable
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function createShmodeVariable(path, name, options)

arguments (Input)
    path (1, 1) string {mustBeFile}
    name (1, 1) string {mustBeNonzeroLengthText}
    options.LongName (1, 1) string {mustBeNonzeroLengthText}
    options.Units (1, 1) string {mustBeNonzeroLengthText}
    options.ChunkSize double {mustBeInteger, mustBePositive} = []
    options.DeflateLevel (1, 1) double {mustBeInteger, mustBeBetween(options.DeflateLevel, 0, 9)} = 0
    options.Shuffle (1, 1) logical = false
end

nModes = ncinfo(path, 'sh_mode').Size;
nTimes = ncinfo(path, 'time').Size;

chunkArgs = {};
if ~isempty(options.ChunkSize)
    assert(isequal(size(options.ChunkSize), [1, 2]) && all(options.ChunkSize <= [nModes, nTimes]), ...
        'ULMO:createShmodeVariable:InvalidChunkSize', 'Supply [modes, times] within the dimension lengths.');
    chunkArgs = {'ChunkSize', options.ChunkSize};
end

nccreate(path, name, 'Dimensions', {'sh_mode', nModes, 'time', nTimes}, ...
    'Format', 'netcdf4', 'Datatype', 'double', 'FillValue', NaN, ...
    'DeflateLevel', options.DeflateLevel, 'Shuffle', options.Shuffle, chunkArgs{:});
if isfield(options, 'LongName')
    ncwriteatt(path, name, 'long_name', char(options.LongName));
end
if isfield(options, 'Units')
    ncwriteatt(path, name, 'units', char(options.Units));
end
ncwriteatt(path, name, 'coordinates', 'sh_degree sh_order');
end
