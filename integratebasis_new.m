%% INTEGRATEBASIS_NEW - Integrates Slepian modes over the specified region.
%
% Syntax
%   eigfunINT = integratebasis_new(eigfun, region, J)
%   eigfunINT = integratebasis_new(eigfun, radius, J, phi, theta)
%
% Input arguments
%   eigfun - Slepian modes to integrate.
%       Supply G from ulmo.slepian.glmalpha or a cell array of spherical
%       harmonic coefficient matrices from localisation.
%       Size: ((L+1)^2, nModes) for G or (1, nModes) for a cell array.
%   region (optional) - Integration region.
%       The integration and concentration regions can differ.
%       Supply a name, {name, buffer}, a constructor cell, a ulmo.GeoRegion
%       object or a closed outline. Repeat the first vertex of each ring
%       at the end of that ring.
%       For a cap, supply its radius or [radius, longitude, colatitude].
%       Unit: degrees for coordinates and radii.
%       Default region: 'africa'.
%   J (optional) - Number of modes to integrate.
%       Default count: all supplied modes.
%   phi (optional) - Longitude of the cap centre.
%       Unit: degrees.
%       Default longitude: 0.
%   theta (optional) - Colatitude of the cap centre.
%       Unit: degrees.
%       Default colatitude: 0.
%   MoreRegionSpecs (optional) - Additional region constructor arguments.
%       Supply a cell array or pass [] to use the region as supplied.
%       Default arguments: {}.
%   ForceNew (name-value) - Whether to recompute cached integrals.
%       Default flag: false.
%   SaveData (name-value) - Whether to save integrals for a named region.
%       Default flag: true.
%
% Output arguments
%   eigfunINT - Integral of each retained mode over the integration region.
%       Multiply by 4*pi*R^2 for area integrals on a sphere of radius R.
%       Size: (1, J).
%       Unit: fraction of the sphere.
%
% Input files
%   EIGFUNINT/EIGFUNINT-<region>-<L>.mat
%   eigfunINT - Cached mode integrals for the named integration region.
%
% Output files
%   EIGFUNINT/EIGFUNINT-<region>-<L>.mat
%   eigfunINT - Mode integrals saved for the named integration region.
%
% Examples
%   % The cache identifies the integration region and degree. Bypass it
%   % when integrating a different basis with the same region and degree.
%   G = ulmo.slepian.glmalpha("greenland", 8);
%   I = integratebasis_new(G, "gulf", 3, ForceNew=true, SaveData=false);
%
% See also
%   ulmo.slepian.glmalpha, PLM2AVG, PLM2AVGP
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)
%   2016/11/01, Chris Harig (charig@email.arizona.edu)

function varargout = integratebasis_new(varargin)
    [eigfun, region, J, phi, theta, forceNew, saveData, beQuiet, callChain] = ...
        parseinputs(varargin{:});

    %% Initialisation
    % Sort out what CC is
    if ischar(eigfun) || isstring(eigfun)
        % Evaluate the specified expression
        eval(eigfun);
    end
    if isnumeric(eigfun)
        % The columns of G give the modes in the supplied order
        % Reorder them into a cell array
        [n, m] = size(eigfun);
        J = conddefval(J, m);
        L = sqrt(n) - 1;
        % This should be an integer
        if (floor(L) ~= L)
            error('Something fishy about your L');
        end

        [~, ~, ~, lmcosi, ~, ~, ~, ~, ~, ronm] = addmon(L);
        % Collect the eigenvector output into a format that PLM2XYZ knows
        % how to interpret

        for j = 1:round(J)
            % Create the blanks
            cosi = lmcosi(:, 3:4);
            % Stick in the coefficients of the 1st eigentaper
            cosi(ronm) = eigfun(:, j);
            % Construct the full matrix
            CC2{j} = [lmcosi(:, 1:2) cosi];
        end

        eigfun = CC2;
    elseif iscell(eigfun)
        % We are all good, just get the size.
        m = size(eigfun, 2);
        J = conddefval(J, m);
        L = addmup(size(eigfun{1}, 1), 'r');
    else
        error('What format is CC?');
    end

    %% Find file
    regionType = regiontype(region);

    if strcmp(regionType, 'geographic')
        dataFile = getoutputfile(region, L);

        if ~forceNew && isfile(dataFile) && ismember('eigfunINT', who('-file', dataFile))
            load(dataFile, 'eigfunINT');

            if ~beQuiet
                fprintf('[ULMO>%s] Loaded %s.\n', ...
                    ulmo.util.formatCallChain(callChain), ...
                    ulmo.util.formatFileLink(dataFile, 'integrated basis functions'));
            end

            if ~isempty(J)

                try
                    eigfunINT = eigfunINT(1:ceil(J));
                    varargout = {eigfunINT};
                    return
                catch
                end

            end

        end

    end

    %% Main
    switch regionType
        case 'geographic'
            % Default parameters
            defval('buf', 0);
            defval('pars', 0);
            rotb = 0;

            % Rotate if needed
            try
                rotb = feval(ulmo.region.regionFuncName(region.Name), 'rotated');
            catch
            end

            if isscalar(rotb) && rotb
                % Return the coordinates and do the rotation
                try
                    [XY, lonc, latc] = region.Lonlat;
                catch
                    [XY, lonc, latc] = feval(ulmo.region.regionFuncName(region.Name), pars, buf);
                end

                [thetap, phip, ~] = ...
                    rottp(deg2rad(90 - XY(:, 2)), deg2rad(XY(:, 1)), ...
                    deg2rad(-lonc), deg2rad(latc), 0);
                lonp = rad2deg(phip);
                latp = 90 - rad2deg(thetap);
                [latf, lonf] = flatearthpoly(latp, lonp);
                XY = [lonf, latf];
            else

                try
                    XY = region.Lonlat;
                catch
                    XY = feval(ulmo.region.regionFuncName(region.Name), ...
                        region.Upscale, region.Buffer);
                end

            end

        case 'lonlat'
            % We have straight coordinates
            XY = region;

        case 'polar'
            XY = [(1:360)', repmat(90 - region, 360, 1)];
            [thetap, phip, ~] = ...
                rottp(deg2rad(90 - XY(:, 2)), deg2rad(XY(:, 1)), ...
                0, deg2rad(-theta), deg2rad(-phi));
            lonp = rad2deg(phip);
            latp = 90 - rad2deg(thetap);
            XY = [lonp, latp];
    end

    % Run parallel if possible
    if exist('eigfunINT', 'var')

        parfor h = length(eigfunINT) + 1:round(J)
            eigfunINT(h) = plm2avg(eigfun{h}, XY);
        end

    else

        parfor h = 1:round(J)
            eigfunINT(h) = plm2avg(eigfun{h}, XY);
        end

    end

    %% Returning requested outpput
    if strcmp(regionType, 'geographic') && saveData
        save(dataFile, 'eigfunINT');

        if ~beQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(dataFile, 'integrated basis functions'));
        end

    end

    varargout = {eigfunINT};
end

%% Subfunctions
function varargout = parseinputs(varargin)
    dfOpt.eigfun = '[~, eigfun] = localization(15, region);';
    dfOpt.region = 'africa';
    dfOpt.truncation = [];
    dfOpt.phi = 0;
    dfOpt.theta = 0;

    ip = inputParser;
    addOptional(ip, 'eigfun', dfOpt.eigfun);
    addOptional(ip, 'region', dfOpt.region, ...
        @(x) isnumeric(x) || iscell(x) || isa(x, 'ulmo.region.GeoRegion') || isempty(x) || ...
        ((ischar(x) || isStringScalar(x)) && ~any(strcmpi(x, ip.Parameters))));
    addOptional(ip, 'J', dfOpt.truncation);
    addOptional(ip, 'phi', dfOpt.phi);
    addOptional(ip, 'theta', dfOpt.theta);
    addOptional(ip, 'MoreRegionSpecs', {});
    addParameter(ip, 'ForceNew', false, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'SaveData', true, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'BeQuiet', false, @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'CallChain', {}, @iscell);
    parse(ip, varargin{:});

    eigfun = conddefval(ip.Results.eigfun, dfOpt.eigfun);
    region = conddefval(ip.Results.region, dfOpt.region);
    J = conddefval(ip.Results.J, dfOpt.truncation);
    phi = conddefval(ip.Results.phi, dfOpt.phi);
    theta = conddefval(ip.Results.theta, dfOpt.theta);
    moreRegionSpecs = conddefval(ip.Results.MoreRegionSpecs, {});
    forceNew = logical(ip.Results.ForceNew);
    saveData = logical(ip.Results.SaveData);
    beQuiet = logical(ip.Results.BeQuiet);
    callChain = [ip.Results.CallChain, {mfilename}];

    if isnumeric(region) && isvector(region) && numel(region) == 3
        phi = region(2);
        theta = region(3);
        region = region(1);
    end
    ulmo.region.mustBeRegionSpec(region, AcceptCapRadius = true, ...
        AcceptLonLat = true, AcceptConstructorCell = true);
    region = ulmo.region.resolveRegionSpec(region, moreRegionSpecs{:});

    varargout = ...
        {eigfun, region, J, phi, theta, forceNew, saveData, beQuiet, callChain};
end

function regionType = regiontype(region)

    if isnumeric(region)

        if isscalar(region)
            % We have a polar cap
            regionType = 'polar';
        else
            % We have straight coordinates
            regionType = 'lonlat';
        end

    elseif isa(region, 'ulmo.region.GeoRegion')
        % We have a geographic region
        regionType = 'geographic';
    else
        error('What format is your region? %s', class(region));
    end

end

function filePath = getoutputfile(region, L)
    dataFolder = fullfile(getenv('IFILES'), 'EIGFUNINT');

    if ~exist(dataFolder, 'dir')
        mkdir(dataFolder);
    end

    fileName = sprintf('EIGFUNINT-%s-%d.mat', region.Id, L);

    filePath = fullfile(dataFolder, fileName);
end
