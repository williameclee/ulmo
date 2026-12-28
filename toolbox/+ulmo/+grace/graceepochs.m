%% GRACEEPOCHS - Obtains observation windows for GRACE and GRACE-FO products.
% Real solution windows remain unchanged. For missing months, outer bounds
% meet adjacent actual solution windows, while internal boundaries align with
% calendar month starts.
%
% Syntax
%   timeBounds = ulmo.grace.graceepochs()
%   timeBounds = ulmo.grace.graceepochs(product)
%   timeBounds = ulmo.grace.graceepochs(product, timelim)
%   timeBounds = ulmo.grace.graceepochs(__, FillGaps=false)
%   [timeBounds, synthetic] = ulmo.grace.graceepochs(__)
%   [timeBounds, synthetic, eqRad] = ulmo.grace.graceepochs(__)
%
% Input arguments
%   product - Product specification cell array {centre, release, degree}
%       - centre: 'CSR', 'GFZ', 'JPL' or 'CSR mascon'. Default is 'CSR'.
%       - release: 'RL05' or 'RL06'. Default is 'RL06'.
%       - degree: RL06 GSM degree 60 or 96. RL05 uses CSR degree 60 and
%           GFZ/JPL degree 90; CSR mascons use RL06 degree 720. These fixed
%           product degrees override the supplied value, as in ulmo.grace.grace2plmt.
%           Default degree: 60.
%       The default cell array is {'CSR', 'RL06', 60}.
%       Data type: CELL
%       Dimension: [1 x 3]
%   timelim - Inclusive limits on the epoch midpoints.
%       The default is [] (all available epochs).
%       Dimension: [1 x 2] | [2 x 1]
%   FillGaps (name-value) - Whether to insert synthetic epochs for missing months.
%       Default value: true.
%
% Output arguments
%   timeBounds - Start and end timestamps of each solution window in midpoint order.
%       Data type: DATETIME
%       Dimension: [N x 2]
%   synthetic - Logical flag indicating synthetic (gap-filled) windows.
%       All entries are false when FillGaps=false.
%       Dimension: [N x 1]
%   eqRad - Common source reference equatorial radius.
%       All source files for the product must agree within 1e-6 m,
%       including files outside timelim.
%       Unit: m.
%
% See also
%   FILLGRACEEPOCHS, ulmo.time.selectTimeRange, ulmo.time.buildEpochBounds, ulmo.grace.grace2plmt
%
% Created by
%   2026/09/25, En-Chi Lee (williameclee@arizona.edu)
%
% Last modified
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function [timeBounds, synthetic, eqRad] = graceepochs(product, timelim, options)

    arguments (Input)
        product {mustBeGraceSHProduct} = {'CSR', 'RL06', 60}
        timelim {mustBeTimeRange} = []
        options.FillGaps (1, 1) logical = true
    end

    arguments (Output)
        timeBounds (:, 2) datetime
        synthetic (:, 1) logical
        eqRad (1, 1) double
    end

    product = resolveGraceSHProduct(product);
    [centre, release, degree] = product{:};
    assert(ismember(string(release), ["RL05", "RL06"]), ...
        'ULMO:Epochs:UnsupportedProduct', 'Epoch discovery supports RL05 and RL06 products.');

    if strcmp(centre, 'CSR mascon')
        assert(release == "RL06", 'ULMO:Epochs:UnsupportedProduct', 'CSR mascons require RL06.');
        pattern = 'GSU-2_*_B---_06*';
    elseif release == "RL05"
        switch centre
            case 'CSR', pattern = 'GSM-2_2*-2*_*_UTCSR_0060_0005*';
            case 'GFZ', pattern = 'GSM-2_2*-2*_*_EIGEN_G---_005a';
            case 'JPL', pattern = 'GSM-2_2*-2*_*_JPLEM_0000_0005*';
        end
    else
        assert(ismember(degree, [60, 96]), 'ULMO:Epochs:UnsupportedProduct', ...
            'RL06 GSM epoch discovery supports degree 60 or 96.');
        patterns = {'GSM-2_*_BA01_06*', 'GSM-2_*_BB01_06*'};
        pattern = patterns{1 + (degree == 96)};
    end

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
        [timeBounds, radii] = readGraceEpochs(dataPaths);
        assert(all(abs(radii - radii(1)) < 1e-6), 'ULMO:Epochs:Reference', ...
            'GRACE source files must use a common reference radius.');
        eqRad = radii(1);
    else
        timeBounds = readGraceEpochs(dataPaths);
    end

    if options.FillGaps
        [timeBounds, synthetic] = fillgraceepochs(timeBounds, timelim);
    else
        [~, indices] = ulmo.time.selectTimeRange(mean(timeBounds, 2), timelim);
        timeBounds = timeBounds(indices, :);
        synthetic = false(size(timeBounds, 1), 1);
    end

    time = mean(timeBounds, 2);
    if ~issorted(time)
        [~, order] = sort(time);
        timeBounds = timeBounds(order, :);
        synthetic = synthetic(order);
    end
end
