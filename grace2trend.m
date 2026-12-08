%% GRACE2TREND - Reads GRACE data and computes the mass trend projected onto a set of Slepian functions, with optional corrections applied.
%
% Syntax
%   [date, total] = grace2trend(domain)
%   [date, total] = grace2trend(domain, L, timeRange, fitwhat)
%   [date, total] = grace2trend(domain, L, timeRange, fitwhat, product, GIACorrection=gia)
%   [date, total] = grace2trend(__, 'Name', Value)
%   [date, total, totalerror, totalfit, f, ferror] = grace2trend(__)
%   [__, slept, sleptSig, sleptRes] = grace2trend(__)
%
% Input arguments
%   domain - GeoDomain, geographic function name or domain constructor arguments.
%       Use {name, buffer} for a buffered domain.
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
%   CallChain (name-value) - Calling functions to include in progress messages.
%       Default chain: the current function.
%
% Output arguments
%   date - Time stamps of the time series in DATETIME format
%   total - The total mass localised in the domain
%       The unit is in gigaton (10^12 kg).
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
%   creationDate - UTC datetime when the cache was written.
%
% Last modified
%   2026/12/08, En-Chi Lee (williameclee@gmail.com)

function varargout = grace2trend(domain, L, timeRange, fitwhat, product, options)
    arguments (Input)
        domain {mustBeNonempty, mustBeGraceDomain(domain, "trend")}
        L double {mustBeNonempty} = 30
        timeRange datetime {mustBeNonempty, mustBeTimeRange} = [datetime(2003, 1, 1), datetime(2022, 12, 31)]
        fitwhat double {mustBeNonempty} = [3, 365.25, 182.625, 161]
        product {mustBeGraceProduct} = {'CSR', 'RL06', 60}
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

    product = resolveGraceProduct(product);
    gia = options.GIACorrection;
    selection = gracecorrections(product{2}, options);
    callChain = {mfilename};
    if isfield(options, 'CallChain')
        callChain = [options.CallChain, callChain];
    end

    domain = resolveGraceDomain(domain);

    if islogical(gia) && gia
        gia = 'Paulson07';
    end

    [outputPath, ~, outputExists] = outputfile(domain);
    corrections = {gia, selection.Deg1Correction, selection.C2030Correction};

    %% Loading precomuted data
    if nargout <= 6 && ~options.ForceNew

        if outputExists
            load(outputPath, 'G2T');

            iExp = experimentnumber( ...
                G2T, domain, L, timeRange, product, corrections);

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
                        mass2weq({total, totalerror, totalfit, fitparams, fitparamerrors}, domain);
                    % total = mass2weq(total, domain);
                    % totalerror = mass2weq(totalerror, domain);
                    % totalfit = mass2weq(totalfit, domain);
                    % fitparams = mass2weq(fitparams, domain);
                    % fitparamerrors = mass2weq(fitparamerrors, domain);
                end

                varargout = ...
                    {date, total, totalerror, totalfit, fitparams, fitparamerrors};

                return
            end

        end

    end

    %% Loading data
    [slept, ~, date, ~, G, ~, V, N] = ...
        grace2slept_new(product, domain, L, ...
        "TimeRange", timeRange, "Unit", 'SD', ...
        "Deg1Correction", selection.Deg1Correction, "C2030Correction", selection.C2030Correction, ...
        "SaveData", options.SaveData, "BeQuiet", options.BeQuiet);

    % Correct for GIA
    if gia
        [~, giaSlept] = ...
            gia2slept(date, gia, domain, L, "BeQuiet", options.BeQuiet);
        slept = slept - giaSlept;
    end

    %% Computing trends
    [sleptSig, sleptRes, ~, ~, total, alphavarall, fitparams, ...
         fitparamerrors, totalfit] = ...
        slept2resid_new(slept, date, fitwhat, "Domain", domain, ...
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

        G2T(h).Domain = domain;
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
            mass2weq({total, totalerror, totalfit, fitparams, fitparamerrors}, domain);
        % total = mass2weq(total, domain);
        % totalerror = mass2weq(totalerror, domain);
        % totalfit = mass2weq(totalfit, domain);
        % fitparams = mass2weq(fitparams, domain);
        % fitparamerrors = mass2weq(fitparamerrors, domain);
    end

    varargout = ...
        {date, total, totalerror, totalfit, fitparams, ...
         fitparamerrors, slept, sleptSig, sleptRes, N, G, V};

end

%% Subfunctions
function [outputPath, outputFolder, outputExists] = outputfile(domain)
    outputFolder = fullfile(getenv('IFILES'), upper(mfilename));

    if ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end

    outputFile = sprintf('%s-%s.mat', mfilename, domain.Domain);
    outputPath = fullfile(outputFolder, outputFile);

    outputExists = exist(outputPath, "file");

end

function iExp = ...
        experimentnumber(G2T, domain, L, timeRange, product, corrections)
    iExp = nan;

    for iiExp = 1:length(G2T)

        if isequal(G2T(iiExp).Domain, domain) && ...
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
