%% WRITEKERNELFIXTURE - Writes a synthetic kernel for default quadrature without rotation.
%
% Created by
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)

function path = writeKernelFixture(folder, id, kernel, XY)
    L = sqrt(size(kernel, 1)) - 1;
    path = fullfile(folder, "KERNELC-" + id + "-L" + L + "-G101.nc");
    [~, ~, ~, ~, ~, ~, orders, degrees] = addmon(L);
    ulmo.nc.writeShCoordinate(path, degrees, orders, Alias = 1);
    ulmo.nc.writeShCoordinate(path, degrees, orders, Alias = 2);
    ulmo.nc.writeVariable(path, 'localisation_kernel', kernel, Dimensions = {'sh_mode_1', 'sh_mode_2'});
    ulmo.nc.writeVariable(path, 'lon', XY(:, 1), Dimensions = {'vertex'});
    ulmo.nc.writeVariable(path, 'lat', XY(:, 2), Dimensions = {'vertex'});
end
