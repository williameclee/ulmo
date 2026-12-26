%% KERNELCP_DEMO5
% This is demo 5 from ulmo.slepian.kernelcp.
%
% See also
%   ulmo.slepian.kernelcp, KERNELCP_DEMO1, KERNELCP_DEMO2, KERNELCP_DEMO3, KERNELCP_DEMO4
%
% Last modified by
%   2026/12/26, En-Chi Lee (williameclee@gmail.com)

function kernelcp_demo5
    Lmax = 22;
    dom = 'greenland';
    % Compare the same boundary without reusing the upstream kernel cache.
    upscale = 10;
    K2 = kernelc(Lmax, dom, upscale);
    K1 = ulmo.slepian.kernelcp(Lmax, dom, upscale, ForceNew=true, SaveData=false);
    difer(K2 - K1)
end
