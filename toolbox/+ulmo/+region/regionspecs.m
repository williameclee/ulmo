%% ulmo.region.regionspecs - Normalises positional boundary arguments into a region specification.
%
% Syntax
%   [spec, upscale, buf, inclang, moreBuf] = ulmo.region.regionspecs(region)
%   [spec, upscale, buf, inclang, moreBuf] = ulmo.region.regionspecs(region, upscale, buf, inclang, moreBuf)
%
% The first argument can be a cell containing the leading positional inputs.
% Region names in the returned specification and buffer pairs are scalar strings.
% The defaults are [], 0, [-90, 90] and {}. A scalar inclination gives a
% symmetric interval. Additional buffers are region-name and width pairs.
% The output omits zero widths and sorts the remaining pairs by region name,
% retaining the last nonzero width for each name.

function varargout = regionspecs(varargin)
    upscaleDefault = [];
    bufDefault = 0;
    inclangDefault = 90;
    moreBufferDefault = {};
    p = inputParser;
    addRequired(p, 'Region', @mustBeTextScalar);
    addOptional(p, 'Upscale', upscaleDefault, ...
        @(x) (isnumeric(x) && isscalar(x)) || isempty(x));
    addOptional(p, 'Buffer', bufDefault, ...
        @(x) (isnumeric(x) && isscalar(x)) || isempty(x));
    addOptional(p, 'Inclang', inclangDefault, ...
        @(x) (isnumeric(x) && length(x) <= 2) || isempty(x));
    addOptional(p, 'MoreBuffer', moreBufferDefault, ...
        @(x) (iscell(x) && mod(length(x), 2) == 0) || isempty(x));

    if iscell(varargin{1})
        varargin = [varargin{1}, varargin(2:end)];
    end

    parse(p, varargin{:});

    region = string(p.Results.Region);
    upscale = p.Results.Upscale;
    buf = p.Results.Buffer;
    inclang = p.Results.Inclang;
    moreBuf = p.Results.MoreBuffer;

    if isempty(upscale)
        upscale = upscaleDefault;
    end

    if isempty(buf)
        buf = bufDefault;
    end

    if isempty(inclang)
        inclang = inclangDefault;
    end

    if isscalar(inclang)
        inclang = [-inclang, inclang];
    end

    if isempty(moreBuf)
        moreBuf = moreBufferDefault;
    end

    moreBufRegion = moreBuf(1:2:end);
    moreBufBuf = moreBuf(2:2:end);

    cellfun(@mustBeTextScalar, moreBufRegion);
    moreBufRegion = lower(string(moreBufRegion));

    if any(cellfun(@(x) ~(isnumeric(x) && isscalar(x)), moreBufBuf))
        error('Buffer values must be scalars');
    elseif any(cellfun(@(x) x < 0, moreBufBuf))
        error('Buffer values must be non-negative');
    end

    % Remove zero buffer values
    isZeroBuf = cellfun(@(x) x == 0, moreBufBuf);
    moreBufRegion = moreBufRegion(~isZeroBuf);
    moreBufBuf = moreBufBuf(~isZeroBuf);

    % Sort region names and keep the last nonzero width for each name.
    [moreBufRegion, idx] = unique(moreBufRegion, 'last');
    moreBufBuf = moreBufBuf(idx);
    moreBuf = [num2cell(moreBufRegion(:).'); moreBufBuf(:).'];
    moreBuf = moreBuf(:)';

    regionSpec = ...
        {region, 'Upscale', upscale, 'Buffer', buf, ...
         'Inclang', inclang, 'MoreBuffer', moreBuf};

    varargout = {regionSpec, upscale, buf, inclang, moreBuf};
end
