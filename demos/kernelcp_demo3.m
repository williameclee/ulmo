%% KERNELCP_DEMO3
%
% Last modified by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function kernelcp_demo3
    % Reconcile the indexing of KERNELC | KLMLMP and GLMALPHA
    Klmlmp = ulmo.slepian.kernelcp("australia", 18, Upscale=10); %#ok<NASGU>
    % Actually, just see inside GLMALPHA or LOCALIZATION, that will do
end
