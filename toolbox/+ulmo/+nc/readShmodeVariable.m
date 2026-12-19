%% READSHMODEVARIABLE - Reads selected timestamps and degrees of a real harmonic field.
%
% Syntax
%   values = ulmo.nc.readShmodeVariable(path, name)
%   values = ulmo.nc.readShmodeVariable(path, name, first, count, Lmax)
%
% Input arguments
%   path - NetCDF file containing the field.
%   name - Name of the data variable.
%   first (optional) - One-based index of the first timestamp.
%       Default index: 1.
%   count (optional) - Number of consecutive timestamps, including zero.
%       Default count: Inf (through the last timestamp).
%   Lmax (optional) - Highest degree to read, limited to the stored degree.
%       Default degree: [] (all modes).
%
% Input file content
%   The named variable has dimensions (time, sh_mode) in netCDF, with
%   complete degrees from zero and signed orders from -l through l.
%
% Output arguments
%   values - One column per selected timestamp.
%       Size: (nModes, nTimes).
%
% See also
%   ulmo.nc.readTimeAxis, ulmo.nc.readTimeBound, ulmo.nc.writeShmodeVariable
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)

function values = readShmodeVariable(path, name, first, count, Lmax)

arguments (Input)
    path (1, 1) string {mustBeFile}
    name (1, 1) string {mustBeNonzeroLengthText}
    first (1, 1) double {mustBeInteger, mustBePositive} = 1
    count (1, 1) double {mustBeNonnegative} = Inf
    Lmax double {mustBeScalarOrEmpty, mustBeInteger, mustBeNonnegative} = []
end

if count ~= Inf
    mustBeInteger(count);
end

% Complete degrees form a contiguous prefix in signed order.
fieldSize = ncinfo(path, name).Size;
nModes = fieldSize(1);
if ~isempty(Lmax)
    nModes = min(nModes, (Lmax + 1)^2);
end
if count == 0
    values = zeros(nModes, 0);
    return
end

values = ncread(path, name, [1, first], [nModes, count]);
values = reshape(values, nModes, []);
end
