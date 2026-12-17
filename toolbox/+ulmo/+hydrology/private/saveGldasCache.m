%% SAVEGLDASCACHE - Saves a complete GLDAS surface load record in netCDF-4.
% Supply Lon and Lat for grids in (lon, lat, time) order or Lmax for
% harmonic coefficients in (time, degree/order pair, [l, m, C, S]) order.
% Both files use the same epoch bounds, quantity and creation time convention.

function saveGldasCache(path, landLoad, time, timeBound, product, component, options)

arguments (Input)
    path
    landLoad (:, :, :) double
    time (:, 1) datetime
    timeBound (:, 2) datetime
    product (1, 1) ulmo.hydrology.GLDASProduct
    component (1, 1) string
    options.Lon = []
    options.Lat = []
    options.Lmax = []
end

folder = fileparts(path);
if ~isfolder(folder)
    mkdir(folder);
end
tmpPath = [tempname(folder), '.nc'];
cleanup = onCleanup(@() deletefileifpresent(tmpPath));

origin = datetime(2000, 1, 1);
writeCoordinate(tmpPath, 'time', seconds(time - origin), 'time', 'seconds since 2000-01-01 00:00:00');
ncwriteatt(tmpPath, 'time', 'calendar', 'proleptic_gregorian');
ncwriteatt(tmpPath, '/', 'product', char(product));
ncwriteatt(tmpPath, '/', 'component', char(component));

% MATLAB lists the dimensions in reverse order. Chunk by epoch for subset reads.
if isempty(options.Lmax)
    writeCoordinate(tmpPath, 'lon', options.Lon, 'longitude', 'degrees_east');
    writeCoordinate(tmpPath, 'lat', options.Lat, 'latitude', 'degrees_north');
    dims = {'lat', numel(options.Lat), 'lon', numel(options.Lon), 'time', numel(time)};
    values = permute(landLoad, [2, 1, 3]);
else
    values = writeHarmonicCoordinates(tmpPath, landLoad, options.Lmax);
    dims = {'sh_mode', size(values, 1), 'time', numel(time)};
end

chunk = [dims{2:2:end}];
chunk(end) = 1;
nccreate(tmpPath, 'land_load', 'Dimensions', dims, 'Datatype', 'double', ...
    'FillValue', NaN, 'ChunkSize', chunk, 'DeflateLevel', 4, 'Shuffle', true);
ncwriteatt(tmpPath, 'land_load', 'long_name', 'water mass per unit area over land');
ncwriteatt(tmpPath, 'land_load', 'units', 'kg m-2');

if ~isempty(options.Lmax)
    ncwriteatt(tmpPath, 'land_load', 'coordinates', 'sh_degree sh_order');
end

if ~isempty(timeBound)
    nccreate(tmpPath, 'time_bounds', 'Dimensions', {'bnds', 2, 'time', numel(time)}, 'Datatype', 'double');
    ncwrite(tmpPath, 'time_bounds', seconds(timeBound - origin).');
    ncwriteatt(tmpPath, 'time_bounds', 'long_name', 'epoch bounds');
    ncwriteatt(tmpPath, 'time', 'bounds', 'time_bounds');
    ncwriteatt(tmpPath, 'land_load', 'cell_methods', 'time: mean');
end
ncwrite(tmpPath, 'land_load', values);

nccreate(tmpPath, 'creation_date', 'Datatype', 'double');
ncwrite(tmpPath, 'creation_date', posixtime(datetime('now', 'TimeZone', 'UTC')));
ncwriteatt(tmpPath, 'creation_date', 'long_name', 'cache creation time');
ncwriteatt(tmpPath, 'creation_date', 'units', 'seconds since 1970-01-01 00:00:00 UTC');
movefile(tmpPath, path, 'f');
end

%% Subfunctions
function writeCoordinate(path, name, values, longName, units)
nccreate(path, name, 'Dimensions', {name, numel(values)}, 'Datatype', 'double', 'Format', 'netcdf4');
ncwrite(path, name, values(:));
ncwriteatt(path, name, 'long_name', longName);
ncwriteatt(path, name, 'standard_name', longName);
ncwriteatt(path, name, 'units', units);
end

function landLoadShmode = writeHarmonicCoordinates(path, landLoadShlmcs, Lmax)
% Use the same permutation as plm2slep_new. Omit the zonal sine coefficients.
[~, ~, ~, ~, ~, ~, orders, degrees, permutation, indices] = addmon(Lmax);
landLoadShcs = reshape(landLoadShlmcs(:, :, 3:4), size(landLoadShlmcs, 1), []);
landLoadShmode = landLoadShcs(:, indices).';
writeModes(path, 'sh_mode', 1:numel(indices), 'real spherical harmonic mode index');
writeModes(path, 'sh_degree', degrees(permutation), 'spherical harmonic degree');
writeModes(path, 'sh_order', orders(permutation), 'signed spherical harmonic order');
ncwriteatt(path, 'sh_order', 'comment', ['Negative orders identify cosine coefficients, ', ...
    'positive orders identify sine coefficients, and order zero identifies the zonal coefficient.']);
nccreate(path, 'max_sh_degree', 'Datatype', 'int32');
ncwrite(path, 'max_sh_degree', int32(Lmax));
ncwriteatt(path, 'max_sh_degree', 'long_name', 'maximum spherical harmonic degree');
end

function writeModes(path, name, values, longName)
nccreate(path, name, 'Dimensions', {'sh_mode', numel(values)}, 'Datatype', 'int32');
ncwrite(path, name, int32(values(:)));
ncwriteatt(path, name, 'long_name', longName);
end
