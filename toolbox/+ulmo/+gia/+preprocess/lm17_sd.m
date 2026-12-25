%% LM17_SD - Converts LM17.3 geoid height to surface load coefficients.
%
% Syntax
%   ulmo.gia.preprocess.lm17_sd()
%   ulmo.gia.preprocess.lm17_sd(inputFolder, outputPath)
%
% Input arguments
%   inputFolder (optional) - Folder containing the LM17.3 grid.
%       Default value: $IFILES/GIA/LM17.3.
%   outputPath (optional) - Path to the coefficient file.
%       Default value: LM17.3_SD.mat in inputFolder.
%
% Input files
%   LM17.3_0.5x0.5_geoid_globe.txt - Global geoid grid.
%
% Output files
%   LM17.3_SD.mat - Degree-180 coefficients stored as lmcosiM.
%
% See also
%   ulmo.gia.gia2plmt
%
% Created by
%   2024/10/03, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2024/10/29, En-Chi Lee (williameclee@gmail.com)

function lm17_sd(varargin)
    %% Initialisation
    % Parse inputs
    ip = inputParser;
    addOptional(ip, 'inputFolder', '', @ischar);
    addOptional(ip, 'outputPath', '', @ischar);
    parse(ip, varargin{:});
    inputFolder = ip.Results.inputFolder;
    outputPath = ip.Results.outputPath;

    % Locate I/O
    if isempty(inputFolder)
        inputFolder = fullfile(getenv('IFILES'), 'GIA', 'LM17.3');
    end

    if isempty(outputPath)
        outputPath = fullfile(inputFolder, 'LM17.3_SD.mat');
    end

    inputPath = fullfile(inputFolder, 'LM17.3_0.5x0.5_geoid_globe.txt');

    if ~isfile(inputPath)
        error('File not found: %s\nPlease download it from %s', ...
            inputPath, 'https://sites.google.com/view/holgersteffenlm/startseite/data')
    end

    %% Load data
    T = readtable(inputPath);
    T.Long = mod(T.Long, 360);

    %% Process data
    % Interpolation
    h = 0.5;
    lon = 0:h:360;
    lat = flip(-90:h:90);
    [lonn, latt] = meshgrid(lon, lat);
    F = scatteredInterpolant(T.Long, T.Lat, T{:, 3}, 'linear', 'nearest');
    z = F(lonn, latt);
    z = z / 1000; % convert to m/yr

    % Convert to spherical harmonics surface density
    geoidPlm = xyz2plm(z, 180);
    sdPlm = plm2pot(geoidPlm, [], [], [], 4);

    %% Save data
    lmcosiM = sdPlm;
    save(outputPath, 'lmcosiM')
    fprintf('%s saved %s\n', upper(mfilename), outputPath)
end
