%% KERNELCP_DEMO5
%
% Last modified by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function kernelcp_demo5
    Lmax = 22;
    dom = 'greenland';
    % Compare the same boundary without reusing the upstream kernel cache.
    upscale = 10;
    K2 = kernelc(Lmax, dom, upscale);
    K1 = ulmo.slepian.kernelcp(dom, Lmax, Upscale=upscale, ForceNew=true, SaveData=false);
    difer(K2 - K1)
end
