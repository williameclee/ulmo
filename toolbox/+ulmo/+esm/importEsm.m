%% IMPORTESM - Imports ESAESM2 Stokes coefficients into a netCDF file.
% Reads GFC files from a source folder and its subdirectories.
% The source may reside on an external drive and is never modified.
%
% Syntax
%   outPath = ulmo.esm.importEsm(inFolder, comp)
%   outPath = ulmo.esm.importEsm(inFolder, comp, "ForceNew", true)
%
% Input arguments
%   inFolder - Folder containing mtmshc_COMPONENT_YYYYMMDD_HH.gfc files.
%   comp - 'A', 'O', 'H', 'I', 'S' or 'AOHIS'.
%   ForceNew (name-value) - Whether to replace an existing prepared NetCDF file.
%       Default option: false (an existing destination raises an error).
%   BeQuiet (name-value) - Whether to suppress the completion message.
%       Default option: false.
%
% Output arguments
%   outPath - Prepared NetCDF file at $IFILES/ESM/ESAESM2/ESAESM2_COMPONENT.nc.
%
% Output file content
%   esm_stokes - Fully normalised, dimensionless Stokes coefficients.
%       Size in file: (time, sh_mode).
%   sh_mode, sh_degree, sh_order - Mode index, degree and signed order.
%   max_sh_degree - Maximum spherical harmonic degree.
%   time - Time stamp.
%   equator_radius - Equatorial reference radius in metres.
%   date_created - Global attribute with the cache creation time in ISO 8601 UTC text.
%
% See also
%   ulmo.esm.esm2plmt
%
% Created by
%   2026/12/19, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2027/01/02, En-Chi Lee (williameclee@gmail.com)

function outPath = importEsm(inFolder, comp, options)

arguments (Input)
    inFolder (1, 1) string {mustBeFolder}
    comp (1, 1) string {mustBeMember(comp, ["A", "O", "H", "I", "S", "AOHIS"])}
    options.ForceNew (1, 1) logical = false
    options.BeQuiet (1, 1) logical = false
end

arguments (Output)
    outPath (1, 1) string
end

% Discover component files and resolve the configured prepared-data destination
[inFiles, outPath] = getIOpaths(inFolder, comp, options.ForceNew);
outFolder = fileparts(outPath);

% Sort the files by sample time before writing consecutive columns
nTimes = numel(inFiles);
time = NaT(nTimes, 1);
for iTime = 1:nTimes
    token = regexp(inFiles(iTime).name, '^mtmshc_' + comp + ...
        '_(\d{8}_\d{2})\.gfc$', 'tokens', 'once');
    assert(~isempty(token), 'ULMO:importEsm:InvalidName', ...
        'Invalid ESM filename: %s', inFiles(iTime).name);
    time(iTime) = datetime(token{1}, 'InputFormat', 'yyyyMMdd_HH');
end

[time, timeOrder] = sort(time);
inFiles = inFiles(timeOrder);
assert(numel(unique(time)) == nTimes && all(mod(hour(time), 6) == 0), ...
    'ULMO:importEsm:InvalidSampling', 'Duplicate or off-grid %s samples.', comp);

% Derive the native degree from the first complete triangle of GFC rows.
[sample, equatorRadius] = readEsm(fullfile(inFiles(1).folder, inFiles(1).name));
Lmax = sample(end, 1);
assert(size(sample, 1) == (Lmax + 1) * (Lmax + 2) / 2, ...
    'ULMO:importEsm:InvalidCoefficients', 'Incomplete harmonics in %s.', inFiles(1).name);
[~, ~, zonal, template] = addmon(Lmax);
labels = template(:, 1:2);
nModes = (Lmax + 1)^2;

% Write the shared coordinate variables once and allocate the compressed variable for batch writes
tmpPath = string(tempname(outFolder)) + ".nc";
cleanup = onCleanup(@() ulmo.util.deleteFileIfPresent(tmpPath));

ulmo.nc.writeTimeCoordinate(tmpPath, time);
ulmo.nc.writeShCoordinate(tmpPath, Lmax);
ulmo.nc.writeVariable(tmpPath, "equator_radius", equatorRadius, ...
    Attributes = {'long_name', 'equatorial reference radius', 'units', 'm'});
ulmo.nc.createShmodeVariable(tmpPath, "esm_stokes", ...
    LongName = "ESAESM2 Stokes coefficients", Units = "1", ...
    ChunkSize = [min(nModes, 1024), min(nTimes, 8)], DeflateLevel = 4, Shuffle = true);

% Read the raw files and write them to cache in batches,
% otherwise the whole array would be too large
batchSize = min(32, nTimes);
esmShlmcs = nan(size(labels, 1), 4, batchSize);
iFirstInBatch = 1;
for iTime = 1:nTimes
    if iTime > 1
        [sample, sampleRadius] = readEsm(fullfile(inFiles(iTime).folder, inFiles(iTime).name));
        assert(sampleRadius == equatorRadius, ...
            'ULMO:importEsm:InconsistentRadius', ...
            'Reference radius differs in %s.', inFiles(iTime).name);
    end

    assert(isequal(sample(:, 1:2), labels) && all(sample(zonal, 4) == 0), ...
        'ULMO:importEsm:InvalidCoefficients', ...
        'Invalid harmonic rows or nonzero zonal sines in %s.', inFiles(iTime).name);

    iInBatch = iTime - iFirstInBatch + 1;
    esmShlmcs(:, :, iInBatch) = sample;
    if iInBatch == batchSize || iTime == nTimes
        esmShmode = ulmo.sh.shlmcs2shmode(esmShlmcs(:, :, 1:iInBatch), DimensionOrder = "timelast");
        ncwrite(tmpPath, 'esm_stokes', esmShmode, [1, iFirstInBatch]);
        iFirstInBatch = iTime + 1;
    end
end

ulmo.nc.writeCreationTime(tmpPath);
movefile(tmpPath, outPath, 'f');

if ~options.BeQuiet
    fprintf('[ULMO>%s] Saved %s (aggregated from %d files).\n', mfilename, outPath, nTimes);
end

end

%% Subfunctions
% Parse one single file
function [esm, eqRad] = readEsm(path)
contents = fileread(path);
endHeader = regexp(contents, '(?m)^end_of_head[^\r\n]*\r?\n', 'end', 'once');
assert(~isempty(endHeader), ...
    'ULMO:importEsm:InvalidHeader', 'Missing end_of_head in %s', path);
radTxt = regexp(contents(1:endHeader), '(?m)^radius[ \t]+(\S+)', 'tokens', 'once');
eqRad = NaN;

if ~isempty(radTxt)
    eqRad = str2double(regexprep(radTxt{1}, '[dD]', 'E'));
end

assert(isscalar(eqRad) && isfinite(eqRad) && eqRad > 0, ...
    'ULMO:importEsm:InvalidRadius', 'Missing or invalid radius in %s', path);

data = regexprep(contents(endHeader + 1:end), '[dD]', 'E');
cols = textscan(data, '%s%f%f%f%f', 'ReturnOnError', false);
esm = [cols{2:5}];
esm = sortrows(esm, [1, 2]);
assert(~isempty(esm) && all(strcmp(cols{1}, 'gfc')) && all(isfinite(esm), 'all') && ...
    all(esm(:, 1:2) >= 0 & esm(:, 1:2) == fix(esm(:, 1:2)), 'all'), ...
    'ULMO:importEsm:InvalidCoefficients', 'Incomplete or invalid harmonics in %s', path);
end

% Resolve the output under IFILES and recursively discover source component files.
function [inFiles, outPath] = getIOpaths(inFolder, comp, forceNew)
dataRoot = getenv('IFILES');
assert(~isempty(dataRoot), 'ULMO:importEsm:MissingDataRoot', ...
    'Set IFILES before importing ESM fields.');
outFolder = fullfile(dataRoot, 'ESM', 'ESAESM2');
outPath = fullfile(outFolder, "ESAESM2_" + string(comp) + ".nc");
assert(forceNew || ~isfile(outPath), ...
    'ULMO:importEsm:FileExists', ...
    'Prepared data already exist. Use ForceNew=true to replace %s.', outPath);
inFiles = dir(fullfile(inFolder, '**', "mtmshc_" + string(comp) + "_*.gfc"));
assert(~isempty(inFiles), ...
    'ULMO:importEsm:MissingData', 'No ESM files found in %s.', inFolder);

if ~isfolder(outFolder)
    mkdir(outFolder);
end

end
