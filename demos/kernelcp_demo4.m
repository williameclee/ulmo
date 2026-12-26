%% KERNELCP_DEMO4
% This is demo 4 from ulmo.slepian.kernelcp.
%
% See also
%   ulmo.slepian.kernelcp, KERNELCP_DEMO1, KERNELCP_DEMO2, KERNELCP_DEMO3, KERNELCP_DEMO5
%
% Last modified by
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function kernelcp_demo4
    L = 18;
    [Klmlmp, ~, ~, ~] = ulmo.slepian.kernelcp(L, 'antarctica', 10, [], 1);
    % Diagonalize
    [C, ~] = eig(Klmlmp);
    % What's up with the eigenvalues? They have small imaginary parts when
    % their magnitude is small.
    difer(eye(size(C)) - (C' * C))
    % If it fails the test, it will be due to this numerical degeneracy!

    % However, the large-eigenvalue ones should still look good!
    % These rotated kernels (whose eigenfunctions should be right on
    % Antarctica without any further ado!) should be orthonormal!
    [dems, dels, ~, ~, mzin] = addmon(L);
    % Preallocate/initialize cell array
    J = size(C, 2);
    CC = cellnan(J, length(dels), 2);
    % See in LOCALIZATION and GLMALPHA
    for index = 1:J
        % Note that you can undo this using the rinm variable in ADDMON
        CC{index} = reshape(insert(C(:, index), 0, mzin), 2, length(dems))';
        plotplm([dels, dems, CC{index}], [], [], 2, 0.5, "BeQuiet", true);
        view(145, -65)
        pause
    end

end
