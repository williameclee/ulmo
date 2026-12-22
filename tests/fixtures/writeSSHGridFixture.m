%% WRITESSHGRIDFIXTURE - Writes longitude-first test grids in ULMO netCDF order.

function writeSSHGridFixture(path, dates, lon, lat, ssh, sigma)
if isfile(path)
    delete(path);
end
ulmo.nc.writeTimeCoordinate(path, dates, [dates - days(5), dates + days(5)]);
ulmo.nc.writeCoordinate(path, 'lon', lon);
ulmo.nc.writeCoordinate(path, 'lat', lat);
dims = {'lat', 'lon', 'time'};
ulmo.nc.writeVariable(path, 'ssh', permute(ssh, [2 1 3]), Dimensions = dims);
if nargin == 6
    ulmo.nc.writeVariable(path, 'ssh_std', permute(sigma, [2 1 3]), Dimensions = dims);
end
end
