%% ESM2PLMT_DEMO - Displays ESM components for one GRACE epoch.
% Compares native and truncated H, I and O surface load fields.
%
% Syntax
%   esm2plmt_demo(timeRange)
%   esm2plmt_demo(timeRange, "Loutput", 45)
%
% Input arguments
%   timeRange - Inclusive limits that select exactly one epoch by midpoint.
%   Loutput (name-value) - Truncated output degree.
%       Default degree: 60.
%   ColorLimits (name-value) - H, I, O display limits.
%       Unit: mm equivalent water height.
%       Default limits: [500, 500, 100].
%
% See also
%   ulmo.esm.esm2plmt
%
% Created by
%   2026/10/31, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

function esm2plmt_demo(timeRange, options)

    arguments (Input)
        timeRange datetime {mustBeNonempty, mustBeTimeRange}
        options.Loutput (1, 1) double {mustBeInteger, mustBePositive} = 60
        options.ColorLimits (1, 3) double {mustBePositive, mustBeFinite} = [500, 500, 100]
    end

    graceTime = NaT;
    fields = struct;
    nRows = (options.Loutput + 1) * (options.Loutput + 2) / 2;

    for comp = ["H", "I", "O"]
        [native, time] = ulmo.esm.esm2plmt(comp, timeRange, "GRACE", ...
            Quantity="SD", OutputFormat="traditional", SaveData=false);
        assert(~isempty(time), 'ULMO:esm2plmt_demo:NoEpoch', ...
            'The time range contains no GRACE epoch midpoint for %s.', comp);
        assert(isscalar(time), 'ULMO:esm2plmt_demo:MultipleEpochs', ...
            'The time range contains %d GRACE epoch midpoints for %s. Select one.', numel(time), comp);
        if isnat(graceTime)
            graceTime = time;
        end
        assert(time == graceTime, 'ULMO:esm2plmt_demo:InconsistentEpochs', ...
            'The GRACE epoch midpoints for H and %s differ.', comp);
        assert(all(isfinite(native(:, 3:4)), 'all'), 'ULMO:esm2plmt:NoSamples', ...
            'No valid %s field is available for the selected GRACE epoch.', comp);
        assert(options.Loutput <= native(end, 1), ...
            'ULMO:esm2plmt:InvalidDegree', 'Demo output degree must not exceed the source degree.');
        fields.(comp).nativeSD = native;
        fields.(comp).truncatedSD = native(1:nRows, :);
    end

    plot_esm_epoch(fields, graceTime, 'ColorLimits', options.ColorLimits);
end

%% Subfunctions
function plot_esm_epoch(fields, time, options)

    arguments (Input)
        fields (1, 1) struct
        time (1, 1) datetime
        options.ColorLimits (1, 3) double {mustBePositive, mustBeFinite} = [500, 500, 100]
    end

    % Arrange components by row and native/truncated products by column.
    comps = ["H", "I", "O"];
    names = ["Terrestrial hydrology", "Land ice", "Ocean"];
    variants = ["nativeSD", "truncatedSD"];
    grids = cell(3, 2);
    degrees = zeros(3, 2);

    for row = 1:3

        for column = 1:2
            coeffs = fields.(comps(row)).(variants(column));
            % Synthesize on one global grid without a coastal mask so spectral spreading
            % remains visible when comparing the two degree limits.
            [grids{row, column}, lon, lat] = plm2xyz(coeffs, ...
                0.5, [-180, 90, 180, -90], 'BeQuiet', true);
            assert(all(isfinite(grids{row, column}), 'all'));
            degrees(row, column) = coeffs(end, 1);
        end

    end

    %% Plotting
    coast = load('coastlines');
    figHandle = figure('Visible', 'on');
    sgtitle(figHandle, ...
        sprintf('ESAESM2 component mass anomalies (%s)', string(time, 'MMM yyyy')));
    % Interpolate a diverging palette centered on zero mass anomaly
    anchors = [0.10, 0.25, 0.55; 0.33, 0.65, 0.83; 0.97, 0.97, 0.94; ...
                   0.90, 0.49, 0.32; 0.58, 0.08, 0.16];
    colours = interp1(linspace(0, 1, size(anchors, 1)), anchors, linspace(0, 1, 257));

    for row = 1:3

        for column = 1:2
            ax = subplot(3, 2, 2 * (row - 1) + column, 'Parent', figHandle);
            imagesc(ax, lon(:), lat(:), grids{row, column});
            set(ax, 'YDir', 'normal', 'XTick', -180:60:180, 'YTick', -60:30:60, ...
                'Box', 'on', 'Layer', 'top');
            hold(ax, 'on');
            plot(ax, coast.coastlon, coast.coastlat, 'Color', [0.22, 0.24, 0.26]);
            xlim(ax, [-180, 180]);
            ylim(ax, [-90, 90]);
            pbaspect(ax, [2, 1, 1]);
            % Use the same symmetric limits for both resolutions of each component.
            clim(ax, [-options.ColorLimits(row), options.ColorLimits(row)]);
            colormap(ax, colours);

            if column == 1
                descriptor = "{\itL} = {\itL}_{data} =";
            else
                descriptor = "{\itL} =";
            end

            title(ax, sprintf('%s (%s %d)', names(row), descriptor, degrees(row, column)));

            bar = colorbar(ax, 'eastoutside');
            bar.Ticks = linspace(-options.ColorLimits(row), options.ColorLimits(row), 5);
            bar.Label.String = 'mm EWH';
        end

    end

end
