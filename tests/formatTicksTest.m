%% FORMATTICKSTEST - Checks geographical tick positions and labels.

classdef formatTicksTest < matlab.unittest.TestCase

    properties
        Axes
    end

    methods (TestMethodSetup)
        function createAxes(testCase)
            fig = figure('Visible', 'off');
            testCase.addTeardown(@delete, fig);
            testCase.Axes = axes(fig);
        end
    end

    methods (Test)
        function formatsCurrentAxes(testCase)
            ax = testCase.Axes;
            lon = 0:90:360;
            lat = [-0.5, 0, 0.5];
            xticks(ax, lon);
            yticks(ax, lat);

            ulmo.plot.formatlonticks()
            ulmo.plot.formatlatticks()

            testCase.verifyEqual(xticks(ax), lon);
            testCase.verifyEqual(yticks(ax), lat);
            testCase.verifyEqual(string(xticklabels(ax)), ["0°"; "90°E"; "180°W"; "90°W"; "0°"]);
            testCase.verifyEqual(string(yticklabels(ax)), ["0.5°S"; "0°"; "0.5°N"]);
        end

        function targetsExplicitAxes(testCase)
            ax = testCase.Axes;
            other = axes(ax.Parent);
            xticks(other, [1, 2]);
            yticks(other, [3, 4]);

            ulmo.plot.formatlonticks(ax, {-0.05, 0, 0.05})
            ulmo.plot.formatlatticks(ax, [-45, 0, 45])

            testCase.verifyEqual(string(xticklabels(ax)), ["0.05°W"; "0°"; "0.05°E"]);
            testCase.verifyEqual(string(yticklabels(ax)), ["45°S"; "0°"; "45°N"]);
            testCase.verifyEqual(xticks(other), [1, 2]);
            testCase.verifyEqual(yticks(other), [3, 4]);
        end

        function returnsLabelsWithoutApplyingThem(testCase)
            ax = testCase.Axes;
            xticks(ax, [0, 1]);
            yticks(ax, [0, 1]);
            xticklabels(ax, {'west', 'east'});
            yticklabels(ax, {'south', 'north'});

            lonLabels = ulmo.plot.formatlonticks([-90, 90]);
            latLabels = ulmo.plot.formatlatticks({-60, 60});

            testCase.verifyEqual(lonLabels, {'90°W', '90°E'});
            testCase.verifyEqual(latLabels, {'60°S', '60°N'});
            testCase.verifyEqual(xticks(ax), [-90, 90]);
            testCase.verifyEqual(yticks(ax), [-60, 60]);
            testCase.verifyEqual(string(xticklabels(ax)), ["west"; "east"]);
            testCase.verifyEqual(string(yticklabels(ax)), ["south"; "north"]);
        end

        function preservesScalarLabels(testCase)
            ax = testCase.Axes;
            xticks(ax, 270);
            yticks(ax, -30);
            testCase.verifyEqual(ulmo.plot.formatlonticks(ax), '90°W');
            % The existing scalar latitude label retains its minus sign.
            testCase.verifyEqual(ulmo.plot.formatlatticks(ax), '-30°S');
        end
    end
end
