%% GRACEEPOCHS - Obtains observation windows for GRACE and GRACE-FO products.
% Real solution windows remain unchanged. For missing months, outer bounds
% meet adjacent actual solution windows, while internal boundaries align with
% calendar month starts.
%
% Syntax
%   epochs = ulmo.grace.graceepochs()
%   epochs = ulmo.grace.graceepochs(product)
%   epochs = ulmo.grace.graceepochs(product, timelim)
%   [epochs, synthetic] = ulmo.grace.graceepochs(__)
%   [epochs, synthetic, eqRad] = ulmo.grace.graceepochs(__)
%
% Input arguments
%   product (optional) - GRACE source as {centre, release, source degree}.
%       See grace_sh_products.csv for supported centres, releases and source degrees.
%       Release labels are case-insensitive. Numeric releases 5 and 6 are also accepted.
%       A fixed source degree overrides the requested degree with a warning.
%       Default product: {'CSR', 'RL06', 60}.
%       Data type: CELL
%       Dimension: [1 x 3]
%   timelim - Time range of interest
%       A two-element vector [startTime, endTime] specifying the time range
%       to restrict output epochs. If empty, the full time span of available
%       data is returned.
%       The default is [] (all available epochs).
%       Data type: DATETIME | DOUBLE (datenum)
%       Dimension: [1 x 2] | [2 x 1]
%
% Output arguments
%   epochs - Start and end timestamps of each solution window.
%       Data type: DATETIME
%       Dimension: [N x 2]
%   synthetic - Logical flag indicating synthetic (gap-filled) windows.
%       Dimension: [N x 1]
%   eqRad - Common source reference equatorial radius.
%       All source files for the product must agree within 1e-6 m,
%       including files outside timelim.
%       Unit: m.
%
% Notes
%   Select epochs(~synthetic, :) to retain only actual solution windows.
%
% See also
%   FILLGRACEEPOCHS, ulmo.time.buildEpochBounds, ulmo.grace.grace2plmt
%
% Created by
%   2026/09/25, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function [epochs, synthetic, eqRad] = graceepochs(product, timelim)

    arguments (Input)
        product (1, 3) cell = {'CSR', 'RL06', 60}
        timelim {mustBeTimeRange} = []
    end

    arguments (Output)
        epochs (:, 2) datetime
        synthetic (:, 1) logical
        eqRad (1, 1) double
    end

    if isnumeric(product{2})
        validateattributes(product{2}, {'numeric'}, {'scalar', 'real', 'integer', 'finite'});
        product{2} = sprintf('RL%02d', product{2});
    end
    mustBeGraceSHProduct(product);
    product{2} = upper(product{2});
    product = resolveGraceSHProduct(product);
    [centre, release, degree] = product{:};
    pattern = getGraceSHFilePattern(centre, release, degree);

    if ~isempty(getenv('ORIGINALGRACEDATA'))
        folder = fullfile(getenv('ORIGINALGRACEDATA'), release, centre);
    elseif ~isempty(getenv('GRACEDATA'))
        folder = fullfile(getenv('GRACEDATA'), 'raw', release, centre);
    else
        folder = fullfile(getenv('IFILES'), 'GRACE', 'raw', release, centre);
    end

    files = dir(fullfile(folder, pattern));

    if isempty(files)
        error('ULMO:Epochs:MissingReference', 'No reference GRACE files found in %s.', folder);
    end

    dataPaths = fullfile(folder, string({files.name}).');

    if nargout >= 3
        [epochs, radii] = readGraceEpochs(dataPaths);
        assert(all(abs(radii - radii(1)) < 1e-6), 'ULMO:Epochs:Reference', ...
            'GRACE source files must use a common reference radius.');
        eqRad = radii(1);
    else
        epochs = readGraceEpochs(dataPaths);
    end

    [epochs, synthetic] = fillgraceepochs(epochs, timelim);
end
