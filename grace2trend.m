%% GRACE2TREND - Reads GRACE data and computes the mass trend projected onto a set of Slepian functions, with optional corrections applied.
%
% Syntax
%   [date, total] = grace2trend(region)
%   [date, total] = grace2trend(region, L, timeRange, fitwhat)
%   [date, total] = grace2trend(region, L, timeRange, fitwhat, product, GIACorrection=gia)
%   [date, total] = grace2trend(__, 'Name', Value)
%   [date, total, totalerror, totalfit, f, ferror] = grace2trend(__)
%   [__, slept, sleptSig, sleptRes] = grace2trend(__)
%
% Input arguments
%   region - ulmo.GeoRegion, boundary-function name or region constructor arguments.
%       Use {name, buffer} for a buffered region.
%   L (optional) - Maximum degree or pair [Lmin, Lmax] for the regional basis.
%       Default bandwidth: 30.
%   timeRange (optional) - Inclusive pair of datetime bounds.
%       Default range: 1 January 2003 to 31 December 2022.
%   fitwhat (optional) - Polynomial degree followed by periodic terms in days.
%       Default fit: [3, 365.25, 182.625, 161].
%   product (optional) - GRACE source as {centre, release, source degree}.
%       Centres: CSR, GFZ, JPL or CSR mascon.
%       Releases: "RL04", "RL05" or "RL06". RL04 loading is not implemented.
%       Default product: {'CSR', 'RL06', 60}.
%   GIACorrection (name-value) - GIA model to subtract. Use false to disable
%       the correction or true to select Paulson07.
%       Default model: 'ICE-6G_D'.
%   Deg1Correction (name-value) - Whether to apply TN13.
%       Default selection: enabled for RL06.
%   C2030Correction (name-value) - SLR replacement series, "TN14", "TN11e" or "none".
%       Default series: "TN14" for RL06 and "none" for earlier releases.
%   Normalisation (name-value) - Whether to express mass as water-equivalent height.
%       Default option: true.
%   OnlyTrend (name-value) - Whether to return only the linear fit component.
%       Default option: false.
%   ForceNew (name-value) - Whether to recompute the trend.
%       Default option: false.
%   SaveData (name-value) - Whether to save the computed trend.
%       Default option: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default reporting level: 0.5.
%
% Output arguments
%   date - Time stamps of the time series in DATETIME format
%   total - Total mass integrated over the region (Gt), or water-equivalent
%       height averaged over the region (mm) when Normalisation is enabled.
%   totalerror - The uncertainty (1-sigma) associated with the total time
%       series
%   totalfit - A linear fit to the total
%   f - The parameters for the best-fit line
%       The units are in Gt/yr^p.
%       The second entry is the trend.
%   ferror - The uncertainty associated with the fit parameters
%   slept - The coefficients of each Slepian function
%   sleptSig - The least-squares fitted function for each Slepian
%       coefficient evaluated at those months in the same format
%   sleptRes - Residual time series for each Slepian coefficient
%
% Output file content
%   G2T - One record per saved calculation. Region stores the configured
%       ulmo.GeoRegion used for projection, integration and area normalisation.
%       Remove outdated trend files containing the former Domain field.
%   creationDate - UTC datetime when the cache was written.
%
% See also
%   ulmo.gia.gia2slept, GRACE2SLEPT_NEW
%
% Created by
%   2024/08/13, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/25, En-Chi Lee (williameclee@gmail.com)

function varargout = grace2trend(region, L, timeRange, fitwhat, product, options)
    arguments (Input)
        region {mustBeNonempty, ulmo.region.mustBeRegionSpec(region, AcceptConstructorCell=1)}
        L double {mustBeNonempty} = 30
        timeRange datetime {mustBeNonempty, mustBeTimeRange} = [datetime(2003, 1, 1), datetime(2022, 12, 31)]
        fitwhat double {mustBeNonempty} = [3, 365.25, 182.625, 161]
        product {mustBeGraceSHProduct} = {'CSR', 'RL06', 60}
        options.GIACorrection {mustBeNonempty, mustBeModelOrFlag} = 'ICE-6G_D'
        options.Deg1Correction (1,1) logical
        options.C2030Correction (1,1) string {mustBeMember(options.C2030Correction, ["TN14", "TN11e", "none"])}
        options.Truncation double {mustBeNonempty}
        options.Normalisation (1,1) logical = true
        options.OnlyTrend (1,1) logical = false
        options.ForceNew (1,1) logical = false
        options.SaveData (1,1) logical = true
        options.BeQuiet (1,1) double = 0.5
        options.CallChain cell {mustBeNonempty}
    end

    product = resolveGraceSHProduct(product);
    gia = options.GIACorrection;
    selection = gracecorrections(product{2}, options);
    callChain = {mfilename};
    if isfield(options, 'CallChain')
        callChain = [options.CallChain, callChain];
    end

    region = ulmo.region.resolveRegionSpec(region);

    if islogical(gia) && gia
        gia = 'Paulson07';
    end

    [outputPath, ~, outputExists] = outputfile(region);
    corrections = {gia, selection.Deg1Correction, selection.C2030Correction};

    %% Loading precomuted data
    if nargout <= 6 && ~options.ForceNew

        if outputExists
            load(outputPath, 'G2T');

            iExp = experimentnumber( ...
                G2T, region, L, timeRange, product, corrections);

            if ~isnan(iExp)
                date = G2T(iExp).Date;
                total = G2T(iExp).Total;
                totalerror = G2T(iExp).TotalError;
                totalfit = G2T(iExp).TotalFit;
                fitparams = G2T(iExp).FitParams;
                fitparamerrors = G2T(iExp).FitParamErrors;

                if options.OnlyTrend
                    totalfit = totalfit(:, 2);
                    fitparams = fitparams(2);
                    fitparamerrors = fitparamerrors(2);
                end

                if options.Normalisation
                    [total, totalerror, totalfit, fitparams, fitparamerrors] = ...
                        mass2weq({total, totalerror, totalfit, fitparams, fitparamerrors}, region);
                end

                varargout = ...
                    {date, total, totalerror, totalfit, fitparams, fitparamerrors};

                return
            end

        end

    end

    %% Loading data
    [slept, ~, date, ~, G, ~, V, N] = ...
        grace2slept_new(product, region, L, ...
        "TimeRange", timeRange, "Unit", 'SD', ...
        "Deg1Correction", selection.Deg1Correction, "C2030Correction", selection.C2030Correction, ...
        "SaveData", options.SaveData, "BeQuiet", options.BeQuiet);

    % Correct for GIA
    if gia
        [~, giaSlept] = ...
            ulmo.gia.gia2slept(date, gia, region, L, "BeQuiet", options.BeQuiet);
        slept = slept - giaSlept;
    end

    %% Computing trends
    [sleptSig, sleptRes, ~, ~, total, alphavarall, fitparams, ...
         fitparamerrors, totalfit] = ...
        slept2resid_new(slept, date, fitwhat, "region", region, ...
        "Unit", 'year', "BeQuiet", options.BeQuiet);

    totalerror = sqrt(alphavarall);
    total = total(:)';
    date = date(:)';

    %% Saving and output
    if options.SaveData

        if outputExists
            load(outputPath, 'G2T');
            h = length(G2T) + 1;
        else
            h = 1;
            G2T = struct;
        end

        G2T(h).Region = region;
        G2T(h).L = L;
        G2T(h).TimeRange = timeRange;
        G2T(h).Product = product;
        G2T(h).Corrections = corrections;
        G2T(h).Date = date;
        G2T(h).Total = total;
        G2T(h).TotalError = totalerror;
        G2T(h).TotalFit = totalfit;
        G2T(h).FitParams = fitparams;
        G2T(h).FitParamErrors = fitparamerrors;

        creationDate = datetime('now', 'TimeZone', 'UTC');
        save(outputPath, 'G2T', 'creationDate');

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'data'));
        end

    end

    if options.OnlyTrend
        totalfit = totalfit(:, 2);
        fitparams = fitparams(2);
        fitparamerrors = fitparamerrors(2);
    end

    if options.Normalisation
        [total, totalerror, totalfit, fitparams, fitparamerrors] = ...
            mass2weq({total, totalerror, totalfit, fitparams, fitparamerrors}, region);
    end

    varargout = ...
        {date, total, totalerror, totalfit, fitparams, ...
         fitparamerrors, slept, sleptSig, sleptRes, N, G, V};

end

%% Subfunctions
function [outputPath, outputFolder, outputExists] = outputfile(region)
    outputFolder = fullfile(getenv('IFILES'), upper(mfilename));

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    outputFile = sprintf('%s-%s.mat', mfilename, region.Name);
    outputPath = fullfile(outputFolder, outputFile);

    outputExists = exist(outputPath, "file");

end

function iExp = ...
        experimentnumber(G2T, region, L, timeRange, product, corrections)
    iExp = nan;

    for iiExp = 1:length(G2T)

        if isequal(G2T(iiExp).Region, region) && ...
                isequal(G2T(iiExp).L, L) && ...
                isequal(G2T(iiExp).TimeRange, timeRange) && ...
                isequal(G2T(iiExp).Product, product) && ...
                isequal(G2T(iiExp).Corrections, corrections)
            iExp = iiExp;
            break
        end

    end

end




function mustBeModelOrFlag(value)
    if ~(ischar(value) || istruefalse(value))
        error('ULMO:grace2trend:InvalidInput', 'Specify a model or a logical flag.');
    end
end
