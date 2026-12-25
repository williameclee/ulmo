%% GIAZ2SLEPT - Projects GIA vertical displacement onto a Slepian basis.
%
% Syntax
%   slep = ulmo.gia.giaz2slept(model, [r, phi, theta, omega], L)
%   slep = ulmo.gia.giaz2slept(model, domain, L)
%   slept = ulmo.gia.giaz2slept(years, model, domain, L)
%   slept = ulmo.gia.giaz2slept(time, model, domain, L)
%   slept = ulmo.gia.giaz2slept(__, 'Name', Value)
%   [slept, sleptU, sleptL, total] = ulmo.gia.giaz2slept(__)
%
% Input arguments
%   model - GIA model identifier, such as 'ICE6GD', 'Purcell2016',
%       'Caron18', 'Caron19' or 'LM17.3'. For a Steffen model, use its
%       name, a three-element cell array such as {'Steffen','ice6g','vm5a'},
%       or the path to the Steffen file.
%       Default value: 'Steffen_ice6g_vm5a'.
%   years - Elapsed time in years for a single change.
%   time - Datetime values or serial date numbers relative to the first
%       date, or durations measured from the reference epoch.
%   L (optional) - Requested maximum spherical harmonic degree.
%       Default value: 18.
%   domain - Region specified by a ulmo.GeoRegion object, a region name,
%       a name and buffer in a cell array, or longitude and latitude pairs.
%       Default value: the oceans region with a 1-degree buffer.
%   r - Angular radius of a spherical cap in degrees.
%   phi, theta, omega - Longitude, colatitude and anticlockwise rotation
%       of the cap in degrees. Each defaults to zero.
%   BeQuiet (name-value) - Whether to suppress output messages.
%       Default value: true.
%   MakePlot (name-value) - Whether to plot displacement when the caller
%       requests no outputs.
%       Default value: true.
%
% Output arguments
%   slep - The GIA displacement projected onto the Slepian basis
%       Size: ((L+1)^2, 1).
%       Unit: mm.
%   slept - The GIA displacement time series projected onto the Slepian
%       basis
%       Size: ((L+1)^2, nDates).
%       Unit: mm.
%   sleptU, sleptL - Upper and lower bounds of the coefficients, or [] if unavailable.
%   total - Mean vertical displacement over the region.
%       Size: (nDates, 1).
%       Unit: mm.
%
% Data sources
%   Steffen, H. (2021). Surface Deformations from Glacial Isostatic
%       Adjustment Models with Laterally Homogeneous, Compressible Earth
%       Structure (1.0) [Dataset]. Zenodo. doi: 10.5281/zenodo.5560862.
%
% See also
%   ulmo.gia.giaz2plmt, ulmo.gia.gia2slept
%
% Created by
%   2024/08/15, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function varargout = giaz2slept(varargin)
    %% Initialisation
    % Parse inputs
    [model, L, dYear, domain, beQuiet, makePlot] = ...
        parseinputs(varargin{:});

    %% Loading the model
    % Get the yearly trend
    [wPlm, wUPlm, wLPlm] = ulmo.gia.giaz2plmt(model, L);
    [wSlep, ~, N, ~, G] = ...
        plm2slep_new(wPlm, domain, L, "BeQuiet", beQuiet);
    wSlept = wSlep * dYear;

    if ~isempty(wUPlm) && ~isempty(wLPlm)
        wUSlep = plm2slep_new(wUPlm, domain, L, "BeQuiet", beQuiet);
        wLSlep = plm2slep_new(wLPlm, domain, L, "BeQuiet", beQuiet);
        wUSlept = wUSlep * dYear;
        wLSlept = wLSlep * dYear;
    else
        wUSlept = [];
        wLSlept = [];
    end

    varargout = {wSlept, wUSlept, wLSlept};

    %% Getting the total
    if nargout >= 4
        truncation = round(N);

        eigfunInt = integratebasis_new( ...
            G, domain, truncation, "BeQuiet", beQuiet);
        eigfunInt = eigfunInt(:);
        eigfunInt = eigfunInt * (4 * pi * 6371e3 ^ 2) * 1e-12; % Convert to m^3
        total = eigfunInt' * wSlept(1:truncation, :);
        total = mass2weq(total(:), domain);

        varargout = {wSlept, wUSlept, wLSlept, total};
    end

    if nargout > 0 || ~makePlot
        return
    end

    wPlmt = wPlm;
    wPlmt(:, 3:4) = wPlm(:, 3:4) * dYear(end);
    plotdispmap(model, wPlmt, wSlept, dYear, domain, L);

end

%% Subfunctions
function varargout = parseinputs(varargin)
    % Fallback values
    modelD = 'Steffen_ice6g_vm5a';
    domainD = ulmo.GeoRegion('oceans', "Buffer", 1, "DefaultParams", true);
    LD = 18;
    phiD = 0;
    thetaD = 0;
    omegaD = 0;

    % Allow skipping the time argument
    if nargin > 0 && ...
            (ischar(varargin{1}) || isstring(varargin{1}) || ...
            iscell(varargin{1}))
        varargin(2:end + 1) = varargin;
        varargin{1} = [];
    end

    % Parsing inputs
    p = inputParser;
    addOptional(p, 'Time', [], ...
        @(x) isnumeric(x) || isdatetime(x) || isduration(x) || isempty(x));
    addOptional(p, 'Model', modelD, ...
        @(x) ischar(x) || (iscell(x) && length(x) == 3) || isempty(x));
    addOptional(p, 'Domain', domainD, ...
        @(x) ischar(x) || isstring(x) || iscell(x) ...
        || isa(x, 'ulmo.region.GeoRegion') || isnumeric(x) || isempty(x));
    addOptional(p, 'L', LD, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'phi', phiD, @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'theta', thetaD, @(x) isnumeric(x) || isempty(x));
    addOptional(p, 'omega', omegaD, @(x) isnumeric(x) || isempty(x));
    addParameter(p, 'BeQuiet', true, @istruefalse);
    addParameter(p, 'MakePlot', true, @istruefalse);

    parse(p, varargin{:});
    time = p.Results.Time(:);
    model = conddefval(p.Results.Model, modelD);
    domain = conddefval(p.Results.Domain, domainD);
    L = conddefval(p.Results.L, LD);
    phi = conddefval(p.Results.phi, phiD);
    theta = conddefval(p.Results.theta, thetaD);
    omega = conddefval(p.Results.omega, omegaD);
    beQuiet = logical(p.Results.BeQuiet);
    makePlot = logical(p.Results.MakePlot);

    % Format the time into change in years
    if isempty(time)
        dYear = 1;
    elseif isscalar(time) && isnumeric(time)
        dYear = time;
    elseif isvector(time) && isnumeric(time)
        dYear = (time - time(1)) / days(years(1));
    elseif isvector(time) && isdatetime(time)
        dYear = years(time - time(1));
    elseif isduration(time)
        dYear = years(time);
    end

    dYear = dYear(:)';

    % Change the domain to a ulmo.GeoRegion object if appropriate
    if isnumeric(domain) && isscalar(domain)
        domain = [domain, phi, theta, omega];
    elseif (ischar(domain) || isStringScalar(domain)) && ulmo.region.isRegion(domain)
        domain = ulmo.GeoRegion(domain);
    elseif iscell(domain) && length(domain) == 2
        domain = ...
            ulmo.GeoRegion(domain{1}, "Buffer", domain{2});
    elseif iscell(domain) && length(domain) >= 3
        domain = ulmo.GeoRegion(domain{:});
    end

    varargout = {model, L, dYear, domain, beQuiet, makePlot};

end

function plotdispmap(model, plm, slept, dYear, domain, L)
    %% Preparing the data
    % Get the change rate
    if ~isscalar(dYear)
        slept = squeeze(slept(:, end));
        dYear = dYear(end);
    end

    meshSize = 1;
    mesh = plm2xyz(plm, meshSize, "BeQuiet", true);
    plmLcl = slep2plm_new(slept, domain, L, "BeQuiet", true);
    [meshLcl, lon, lat] = plm2xyz(plmLcl, meshSize, "BeQuiet", true);

    dYear = dYear(end);
    mesh = mesh * dYear;
    meshLcl = meshLcl * dYear;

    coastLonlat = ulmo.region.gshhscoastline('c', 'LonOrigin', 180, "BeQuiet", true);
    domainLonlat = domain.Lonlat('LonOrigin', 180);

    [cLim, cStep] = optimalclim(meshLcl, 'Percentile', 1);
    mesh = max(min(mesh, cLim(2)), cLim(1));
    meshLcl = max(min(meshLcl, cLim(2)), cLim(1));

    %% Plotting
    % Protect underscore in model name
    if iscell(model)
        model = strjoin(model, '_');
    end

    model = strrep(model, '_', '\_');

    figure(999)
    set(gcf, "NumberTitle", 'off', "Name", ...
        sprintf('Localised GIA change in %.1f year(s) (%s)', ...
        dYear, upper(mfilename)))
    clf

    subplot(2, 1, 1)
    title(sprintf('Model: %s (global)', model))
    [~, cLevels] = loadcbar(cLim, cStep, ...
        "Title", 'Vertical displacement [mm]', ...
        "Colormap", 'temperature anomaly');

    hold on
    contourf(lon, lat, mesh, cLevels, 'LineStyle', 'none')
    ulmo.plot.plotqdm(coastLonlat, 'k');
    ulmo.plot.plotqdm(domainLonlat, 'k', 'LineWidth', 1);
    hold off

    subplot(2, 1, 2)
    title(sprintf('Model: %s (localised)', model))
    [~, cLevels] = loadcbar(cLim, cStep, ...
        "Title", 'Vertical displacement [mm]', ...
        "Colormap", 'temperature anomaly');

    hold on
    contourf(lon, lat, meshLcl, cLevels, 'LineStyle', 'none')
    ulmo.plot.plotqdm(coastLonlat, 'k');
    ulmo.plot.plotqdm(domainLonlat, 'k', 'LineWidth', 1);
    hold off
end
