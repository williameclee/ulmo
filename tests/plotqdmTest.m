%% PLOTQDMTEST - Checks map coordinates, line properties and geographical axes.
%
% Created by
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

classdef plotqdmTest < matlab.unittest.TestCase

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
        function shiftsLongitudesAndFormatsAxes(testCase)
            ax = ulmo.plot.plotqdm([-20, 0, 20], [-10, 0, 10], 'k--', 'LineWidth', 2);
            testCase.verifyEqual(ax, testCase.Axes);
            testCase.verifyEqual(ax.Children.XData, [340, 360, 380]);
            testCase.verifyEqual(ax.Children.YData, [-10, 0, 10]);
            testCase.verifyEqual(ax.Children.Color, [0, 0, 0]);
            testCase.verifyEqual(ax.Children.LineStyle, '--');
            testCase.verifyEqual(ax.Children.LineWidth, 2);
            testCase.verifyEqual(ax.XLim, [335, 385]);
            testCase.verifyEqual(ax.YLim, [-15, 15]);
            testCase.verifyTrue(all(endsWith(string(xticklabels(ax)), ["°W", "°", "°E"])));
            testCase.verifyTrue(all(endsWith(string(yticklabels(ax)), ["°S", "°", "°N"])));
        end

        function acceptsBothMatrixOrientations(testCase)
            xy = [10, -5; 30, 15; 40, 0];
            for coords = {xy, xy.'}
                ulmo.plot.plotqdm(coords{1})
                testCase.verifyEqual(testCase.Axes.Children.XData, xy(:, 1).');
                testCase.verifyEqual(testCase.Axes.Children.YData, xy(:, 2).');
            end
        end

        function respectsFullLongitudeSpanAndPoles(testCase)
            ax = ulmo.plot.plotqdm([0, 180, 360], [-89, 0, 89]);
            testCase.verifyEqual(ax.XLim, [0, 360]);
            testCase.verifyEqual(ax.YLim, [-90, 90]);
        end

        function plotsPolygonBoundary(testCase)
            polygon = polyshape([10, 40, 20], [-5, 5, 20]);
            [lon, lat] = boundary(polygon);
            ax = ulmo.plot.plotqdm(polygon);
            testCase.verifyEqual(ax.Children.XData(:), lon(:));
            testCase.verifyEqual(ax.Children.YData(:), lat(:));
        end

        function preservesRegionBoundarySegments(testCase)
            % The fixture includes an island and a disconnected component.
            tests = fileparts(mfilename('fullpath'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(tests, 'fixtures')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(tests), 'aux')));
            region = ulmo.region.GeoRegion("xyzs2slepregionfixture");
            xy = xyzs2slepregionfixture();
            ax = ulmo.plot.plotqdm(region);
            testCase.verifyEqual(ax.Children.XData(:), xy(:, 1));
            testCase.verifyEqual(ax.Children.YData(:), xy(:, 2));
        end
    end
end
