%% WRITEBASISFIXTURE - Writes a synthetic low-pass geographical basis for reader tests.
% Omit the Shannon number to simulate an incomplete cache.
%
% Created by
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)

function path = writeBasisFixture(folder, id, G, V, N)
    L = sqrt(size(G, 1)) - 1;
    J = size(G, 2);
    path = fullfile(folder, "GLMALPHA-" + id + "-L" + L + ".nc");
    ulmo.nc.writeShCoordinate(path, L);
    ulmo.nc.writeCoordinate(path, 'slep_mode', int32(1:J));
    ulmo.nc.writeVariable(path, 'slep_basis', G, Dimensions = {'sh_mode', 'slep_mode'});
    ulmo.nc.writeVariable(path, 'slep_eigval', V, Dimensions = {'slep_mode'});
    ulmo.nc.writeVariable(path, 'max_slep_mode', int32(J));
    ulmo.nc.writeVariable(path, 'min_sh_degree', int32(0));
    if nargin == 5
        ulmo.nc.writeVariable(path, 'shannon_number', N);
    end
end
