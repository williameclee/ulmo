%% SSHPRODUCT - Identifies prepared sea surface height products.
%
% See also
%   ulmo.ssh.ssh2lonlatt, ulmo.ssh.ssh2slept
%
% Created by
%   2025/10/01, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

classdef SSHProduct < uint8
    enumeration
        MEaSUREs (0)
        ORAS5 (1)
        DT2024 (2)
        CMEMS (3)
        NASASSH (4)
    end
end
