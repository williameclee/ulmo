%% GRACE2TREND - Reads GRACE data and computes the mass trend projected onto a set of Slepian functions, with optional corrections applied.
%
% Syntax
%   [date, total] = grace2trend(domain)
%   [date, total] = grace2trend(domain, L, timelim, fitwhat)
%   [date, total] = grace2trend(domain, L, timelim, fitwhat, product, GIACorrection=gia)
%   [date, total] = grace2trend(__, 'Name', Value)
%   [date, total, totalerror, totalfit, f, ferror] = grace2trend(__)
%   [__, slept, sleptSig, sleptRes] = grace2trend(__)
%
% Input arguments
%   domain - The domain of interest
%       - A string of the domain of interest. It must be a function that
%           returns the coordinates of the domain.
%       - A cell array of the domain of interest (string) and the buffer
%           value (scalar): {domain, buf}.
%       - An N-by-2 matrix of the domain of interest in [lon, lat] format.
%       - A GeoDomain object.
%   L - The bandwith of the spherical harmonic coefficients
%       - A scalar L, denoting the maximum degree of the SH coefficients.
%       - A 1-by-2 vector [Lmin, Lmax], denoting the minimum and maximum
%           degree of the SH coefficients.
%   timelim - The time range of GRACE data
%       A 2-by-1 datetime or timenum array specifying the starting and
%       ending time of the GRACE data used.
%       The default range uses all data available.
%   fitwhat - The functions that you would like to fit to the time series
%       data
%       The format of this array is as follows:
%       [P, T1, T2, T3, ...] where
%       - P is either 0/1/2/3 to fit up to either a mean/linear/quadratic/
%           cubic function (if increasing the power of the function reduces
%           variance enough)
%       - Tn is the period in days of a function (i.e. 365.0)
%       Any # of desired periodic functions [days] (including zero) can be
%       included.
%   product - The name of the data product
%       This is a cell array with three parts:
%       - the data center ('CSR', 'GFZ', or 'JPL'),
%       - the release level ('RL04', 'RL05', or 'RL06'),
%       - the dataproduct bandwidth.
%       The default product is {'CSR', 'RL06', 60}.
%   gia - Whether to apply the GIA correction or which model to use
%       When set to FALSE, no corrections are applied.
%       The default option is the ICE6G_D (VM5a) solution as used in the
%       CSR mascon solution.
%   Deg1Correction - Whether to apply TN13. Defaults to true for RL06.
%   C2030Correction - SLR series ("TN14", "TN11e" or "none").
%       Defaults to "TN14" for RL06 and "none" for RL05.
%   ForceNew - Wether or not you want to force recomputation
%       The default option is false.
%   SaveData - Wether or not you want to save the output data
%       The default option is true.
%   BeQuiet - Wether or not you want to suppress output
%       The default option is false.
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

function varargout = grace2trend(domain, bandwidth, timeRange, fitwhat, product, options)
    arguments (Input)
        domain {mustBeDomain}
        bandwidth = 30
        timeRange = [datetime(2003, 1, 1), datetime(2022, 12, 31)]
        fitwhat = [3, 365.25, 182.625, 161]
        product {mustBeProduct} = {'CSR', 'RL06', 60}
        options.L {mustBeNumeric} = bandwidth
        options.TimeRange {mustBeDatePair} = timeRange
        options.FitWhat {mustBeNumeric} = fitwhat
        options.DataProduct {mustBeProduct} = product
        options.GIACorrection {mustBeModelOrFlag} = 'ICE-6G_D'
        options.Deg1Correction = []
        options.C2030Correction = []
        options.Truncation {mustBeNumeric} = []
        options.BeQuiet {mustBeReportingLevel} = 0.5
        options.SaveData {mustBeFlag} = true
        options.ForceNew {mustBeFlag} = false
        options.Normalisation {mustBeModelOrFlag} = true
        options.OnlyTrend {mustBeModelOrFlag} = false
        options.CallChain {mustBeA(options.CallChain, "cell")} = {mfilename}
    end

    L = options.L;
    timeRange = options.TimeRange;
    fitwhat = options.FitWhat;
    if isempty(fitwhat)
        fitwhat = [3, 365.25, 182.625, 161];
    end
    product = options.DataProduct;
    gia = options.GIACorrection;
    selection = gracecorrections(product{2}, options.Deg1Correction, options.C2030Correction);
    beQuiet = uint8(double(options.BeQuiet) * 2);
    saveData = options.SaveData;
    forceNew = options.ForceNew;
    normalise = logical(options.Normalisation);
    onlytrend = logical(options.OnlyTrend);
    callChain = [options.CallChain, {mfilename}];

    % Change the domain to a GeoDomain object if appropriate
    if ischar(domain) || isstring(domain) && exist(domain, "file")
        domain = GeoDomain(domain);
    elseif iscell(domain) && length(domain) == 2
        domain = ...
            GeoDomain(domain{1}, "Buffer", domain{2});
    elseif iscell(domain) && length(domain) >= 3
        domain = GeoDomain(domain{:});
    end

    if islogical(gia) && gia
        gia = 'Paulson07';
    end

    [outputPath, ~, outputExists] = outputfile(domain);
    corrections = {gia, selection.Deg1Correction, selection.C2030Correction};

    %% Loading precomuted data
    if nargout <= 6 && ~forceNew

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

                if onlytrend
                    totalfit = totalfit(:, 2);
                    fitparams = fitparams(2);
                    fitparamerrors = fitparamerrors(2);
                end

                if normalise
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
        "SaveData", saveData, "BeQuiet", beQuiet);

    % Correct for GIA
    if gia
        [~, giaSlept] = ...
            gia2slept(date, gia, domain, L, "BeQuiet", beQuiet);
        slept = slept - giaSlept;
    end

    %% Computing trends
    [sleptSig, sleptRes, ~, ~, total, alphavarall, fitparams, ...
         fitparamerrors, totalfit] = ...
        slept2resid_new(slept, date, fitwhat, "Domain", domain, ...
        "Unit", 'year', "BeQuiet", beQuiet);

    totalerror = sqrt(alphavarall);
    total = total(:)';
    date = date(:)';

    %% Saving and output
    if saveData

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

        if ~beQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                callchaintext(callChain), filehref(outputPath, 'data'));
        end

    end

    if onlytrend
        totalfit = totalfit(:, 2);
        fitparams = fitparams(2);
        fitparamerrors = fitparamerrors(2);
    end

    if normalise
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

function mustBeProduct(value)
    if ~iscell(value) || numel(value) ~= 3
        error('ULMO:grace2trend:InvalidInput', 'Specify the product as {centre, release, degree}.');
    end
end

function mustBeDomain(value)
    if ~(ischar(value) || isstring(value) || iscell(value) || isa(value, 'GeoDomain'))
        error('ULMO:grace2trend:InvalidInput', 'Specify a geographic domain.');
    end
end

function mustBeDatePair(value)
    if ~(isdatetime(value) && numel(value) == 2)
        error('ULMO:grace2trend:InvalidInput', 'Specify two datetime epoch bounds.');
    end
end

function mustBeModelOrFlag(value)
    if ~(ischar(value) || istruefalse(value))
        error('ULMO:grace2trend:InvalidInput', 'Specify a model or a logical flag.');
    end
end

function mustBeFlag(value)
    if ~istruefalse(value)
        error('ULMO:grace2trend:InvalidInput', 'Specify a logical flag.');
    end
end

function mustBeReportingLevel(value)
    if ~(isequal(value, 0.5) || istruefalse(value, true))
        error('ULMO:grace2trend:InvalidInput', 'Specify a reporting level.');
    end
end
