%% RESOLVESLEPIANREGION - Resolves a geographical concentration region.
% For constructor cells, explicit options override the routine's upscaling.
%
% See also
%   GLMALPHA_NEW, KERNELCP_NEW, ulmo.region.resolveRegionSpec
%
% Created by
%   2026/12/11, En-Chi Lee (williameclee@gmail.com)

function region = resolveSlepianRegion(region, upscale)
    arguments (Input)
        region {ulmo.region.mustBeRegionSpec(region, AcceptLonLat=1, AcceptConstructorCell=1)}
        upscale
    end

    if iscell(region) && numel(region) > 2
        region = [{region{1}, 'Upscale', upscale}, reshape(region(2:end), 1, [])];
        region = ulmo.region.resolveRegionSpec(region);
    else
        region = ulmo.region.resolveRegionSpec(region, 'Upscale', upscale);
    end
end
