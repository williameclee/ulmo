%% GRACEDEG2 - Reads and formats the C20 and C30 spherical harmonic corrections from GSFC TN14 or CSR TN11e.
%
% Syntax
%   [c2030data, c2030std, dates] = ulmo.grace.gracedeg2()
%   [c2030data, c2030std, dates] = ulmo.grace.gracedeg2(product)
%   [c2030data, c2030std, dates] = ulmo.grace.gracedeg2(__, Name=Value)
%
% Input arguments
%   product (optional) - Satellite laser ranging series, "TN14" or "TN11e".
%       Default product: "TN14".
%   TimeFormat (name-value) - Format of the epoch midpoints.
%       Supported formats: 'datetime' and 'datenum'.
%       Default time format: 'datetime'.
%   OutputFormat (name-value) - Axis order of the coefficient arrays.
%       Supported formats: 'timefirst' and 'traditional'.
%       Default output format: 'timefirst'.
%   ForceNew (name-value) - Whether to force refetching and processing data.
%       false reuses a complete cache, 0.5 checks file timestamps and true
%       downloads and reprocesses the selected product.
%       Default refresh mode: 0.5.
%   SaveData (name-value) - Whether to save the processed coefficients and dates.
%       Default setting: true.
%   BeQuiet (name-value) - Whether to suppress progress messages.
%       Default setting: false.
%
% Output arguments
%   c2030data - C20 and C30 Stokes coefficients, in that order.
%       Size: (nEpochs, 2) for 'timefirst' or (2, nEpochs) for 'traditional'.
%   c2030std - Coefficient standard deviations.
%   dates - Epoch midpoint.
%       Size: (nEpochs, 1).
%
% Output file content
%   c2030data - C20 and C30 coefficients in (epoch, coefficient) order.
%   c2030std - Standard deviations of the coefficients.
%   dates - Epoch midpoints.
%
% Data sources
%   https://archive.podaac.earthdata.nasa.gov/podaac-ops-cumulus-docs/gracefo/open/docs/TN-14_C30_C20_GSFC_SLR.txt
%   https://ftp.csr.utexas.edu/pub/slr/TN11E/TN11E.txt
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)
%   2021/11/11, Chris Harig (charig@arizona.edu)

function [c2030data, c2030std, dates] = gracedeg2(product, options)

    arguments (Input)
        product (1, 1) string {mustBeMember(product, ["TN14", "TN11e"])} = "TN14"
        options.TimeFormat (1, 1) string {mustBeMember(options.TimeFormat, ["datetime", "datenum"])} = "datetime"
        options.OutputFormat (1, 1) string {mustBeMember(options.OutputFormat, ["timefirst", "traditional"])} = "timefirst"
        options.ForceNew (1, 1) {mustBeNumericOrLogical, mustBeMember(options.ForceNew, [0, 0.5, 1])} = 0.5
        options.SaveData (1, 1) logical = true
        options.BeQuiet (1, 1) logical = false
        options.CallChain (1, :) string {mustBeNonmissing} = strings(1, 0)
    end

    arguments (Output)
        c2030data (:, :) {mustBeA(c2030data, 'double')}
        c2030std (:, :) {mustBeA(c2030std, 'double')}
        dates (:, 1) {mustBeA(dates, {'datetime', 'double'})}
    end

    forceNew = uint8(double(options.ForceNew) * 2);
    callChain = [options.CallChain, "ulmo.grace." + mfilename];

    [downloadFun, inPath, outPath] = getIOfiles(product);

    vars = {'c2030data', 'c2030std', 'dates'};

    if exist(outPath, 'file') && ...
            (forceNew == 0 || ...
            forceNew == 1 && isfile(inPath) && isolder(inPath, outPath, false)) && ...
            all(ismember(vars, who('-file', outPath)))
        data = load(outPath, 'c2030data', 'c2030std', 'dates');

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Loaded %s.\n', ...
                ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(outPath, 'C20/C30 data'));
        end

        [c2030data, c2030std, dates] = formatoutput( ...
            data.c2030data, data.c2030std, data.dates, options.TimeFormat, options.OutputFormat);
        return
    end

    %% Processing raw data
    if ~isfile(inPath) || forceNew == 2
        inPath = downloadFun(BeQuiet = options.BeQuiet, CallChain = callChain);
    end

    [c2030data, c2030std, dates] = readGraceTN14TN11e(inPath);

    % Create a save file
    if options.SaveData
        save(outPath, vars{:}, '-v7.3')

        if ~options.BeQuiet
            fprintf('[ULMO>%s] Saved %s.\n', ...
                ulmo.util.formatCallChain(callChain), ulmo.util.formatFileLink(outPath, 'processed C20/C30 data'));
        end

    end

    % Collect output
    [c2030data, c2030std, dates] = formatoutput( ...
        c2030data, c2030std, dates, options.TimeFormat, options.OutputFormat);
end

%% Subfunctions
% Select the downloader and both local files for the product.
function [downloadFun, inPath, outPath] = getIOfiles(product)

    switch product
        case "TN14"
            downloadFun = @downloadGraceTN14;
            textName = "TN-14_C30_C20_GSFC_SLR.txt";
        case "TN11e"
            downloadFun = @downloadGraceTN11e;
            textName = "TN11E.txt";
    end

    dataFolder = getGraceFolderPath('Degree2');
    inPath = fullfile(dataFolder, textName);
    outPath = fullfile(dataFolder, product + ".mat");
end

% Format outputs
function [c2030data, c2030sigma, dates] = formatoutput( ...
        c2030data, c2030sigma, dates, timeFmt, outputFmt)

    if strcmp(timeFmt, 'datenum')
        dates = datenum(dates); %#ok<DATNM>
    end

    if strcmp(outputFmt, 'traditional')
        c2030data = c2030data';
        c2030sigma = c2030sigma';
    end

end
