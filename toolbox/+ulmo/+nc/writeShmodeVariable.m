%% WRITESHMODEVARIABLE - Writes real spherical harmonic coefficients to netCDF.
%
% Syntax
%   ulmo.nc.writeShmodeVariable(path, name, values)
%   ulmo.nc.writeShmodeVariable(__, LongName = longName, Units = units)
%   ulmo.nc.writeShmodeVariable(__, ChunkSize = [1024, 8], DeflateLevel = 4, Shuffle = true)
%
% Input arguments
%   path - NetCDF-4 file with the sh_mode and time coordinate variables.
%   name - Name of the data variable.
%   values - Variable to write.
%       Size in MATLAB: (nModes, nTimes).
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
%   The variable has dimensions (time, sh_mode) in netCDF and refers to
%   sh_degree and sh_order as auxiliary coordinate variables.
%
% See also
%   ulmo.nc.createShmodeVariable, ulmo.nc.readShmodeVariable
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function writeShmodeVariable(path, name, values, options)

arguments (Input)
    path (1, 1) string
    name (1, 1) string {mustBeNonzeroLengthText}
    values (:, :) double {mustBeReal, mustBeNonempty}
    options.LongName
    options.Units
    options.ChunkSize
    options.DeflateLevel
    options.Shuffle
end

nModes = ncinfo(path, 'sh_mode').Size;
nTimes = ncinfo(path, 'time').Size;
assert(isequal(size(values), [nModes, nTimes]), ...
    'ULMO:writeShmodeVariable:InvalidSize', ...
    'Supply one row per mode and one column per timestamp.');

args = namedargs2cell(options);
ulmo.nc.createShmodeVariable(path, name, args{:});
ncwrite(path, name, values);
end
