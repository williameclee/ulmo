%% ulmo.steric.stericfilepath - Returns the path to a native or derived steric MAT file.
% Resolving the path does not create files or folders.
%
% Syntax
%   outPath = ulmo.steric.stericfilepath(product)
%   outPath = ulmo.steric.stericfilepath(product, timeStep, meshSize, lonOrigin, intpMthd)
%
% Input arguments
%   product - Prepared product identifier accepted by StericProduct.
%   timeStep (optional) - Temporal cache selector.
%       Use a positive number of days or a duration for a fixed time step,
%       'midmonth' for calendar months or 'GRACE' for GRACE epochs.
%       Uses the same temporal cache key as ulmo.steric.steric2slept.
%       Unit: days for numeric values.
%       Default selector: [] (native timestamps).
%   meshSize (optional) - Spatial grid spacing.
%       Unit: degrees.
%       Default spacing: [] (no spacing suffix).
%   lonOrigin (optional) - Longitude centre.
%       Unit: degrees east.
%       Default centre: [] (no origin suffix).
%   intpMthd (optional) - Method for temporal or spatial interpolation.
%       Use 'mean' for fixed-step averaging.
%       Default method: linear.
%
% Output arguments
%   outPath - MAT file path under the product folder in IFILES/STERIC.
%
% Examples
%   nativePath = ulmo.steric.stericfilepath('EN4c14')
%   monthlyPath = ulmo.steric.stericfilepath('EN4c14', 'midmonth')
%   gridPath = ulmo.steric.stericfilepath('EN4c14', [], 1, 180, 'linear')
%
% See also
%   ulmo.steric.stericproductinfo, ulmo.steric.steric2lonlatt,
%   ulmo.steric.steric2gmsl, ulmo.steric.steric2slept, normalisetimeconfig
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/22, En-Chi Lee (williameclee@gmail.com)

function outPath = stericfilepath( ...
        product, timeStep, meshSize, lonOrigin, intpMthd)

    arguments (Input)
        product StericProduct {mustBeScalarOrEmpty}
        timeStep {mustBeTimeStep} = []
        meshSize {mustBePositive} = []
        lonOrigin {mustBeFinite, mustBeReal} = []
        intpMthd (1, 1) string = "linear"
    end

    outFolder = fullfile(getenv("IFILES"), 'STERIC', char(product));

    [timeStep, intpMthd, ~, timeConfig] = normalisetimeconfig(timeStep, intpMthd);
    timeStepStr = '';

    if ~isempty(timeStep)
        timeStepStr = ['-', timeConfig];
    end

    spaceIntpStr = '';

    if ~isempty(meshSize) && ~isempty(lonOrigin)
        spaceIntpStr = ['-H', num2str(meshSize), 'O', num2str(lonOrigin)];
    elseif ~isempty(meshSize)
        spaceIntpStr = ['-H', num2str(meshSize)];
    elseif ~isempty(lonOrigin)
        spaceIntpStr = ['-O', num2str(lonOrigin)];
    end

    intpMethodStr = '';

    if ~isempty(spaceIntpStr) && ~isduration(timeStep)
        % A fixed-step key already includes the interpolation method.
        intpMethodStr = sprintf('-%s', intpMthd);
    end

    outFile = sprintf('%s-StericSeaLevel%s%s%s.mat', ...
        product, timeStepStr, spaceIntpStr, intpMethodStr);

    outPath = fullfile(outFolder, outFile);
end
