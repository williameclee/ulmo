%% GLMALPHA_DEMO1
% This is demo 1 from ulmo.slepian.glmalpha.
%
% Last modified by
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function glmalpha_demo1
    % Note that using ADDMOUT you can get this back to block-diagonal form
    G = ulmo.slepian.glmalpha();
    [~, ~, ~, bl] = addmout(18);
    imagefnan(G(bl, :));
    axis tight
    difer(G' * G - eye(size(G)))
end