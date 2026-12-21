%% GEOMETRYSEGMENTSTEST - Checks vertex order and separators in curve segments.
%
% Last modified
%   2026/12/21, En-Chi Lee (williameclee@gmail.com)

classdef geometrySegmentsTest < matlab.unittest.TestCase
    methods (Test)
        function separateOutlines(t)
            % Keep a closed outline and an open segment distinct.
            first = [10 50; 12 52; 14 50; 10 50];
            second = [30 40; 35 45];
            xy = [first; NaN NaN; second];
            segments = ulmo.region.geometry.splitxy(xy);
            t.verifyEqual(segments, {first; second});
            t.verifyEqual(ulmo.region.geometry.joinxy(segments), xy);
        end

        function closeSeparateOutlines(t)
            % Close only the open segment and preserve the longitude seam.
            first = [179 10; -179 12; -179 10];
            second = [30 40; 35 45; 34 39; 30 40];
            xy = [first; NaN NaN; second];
            expected = [first; first(1, :); NaN NaN; second];
            t.verifyEqual(ulmo.region.geometry.closecoastline(xy), expected);
        end

        function discardIncompleteVertices(t)
            % A single missing coordinate must not split the outline.
            lon = [10; NaN; 12; 13; 14];
            lat = [50; 51; 52; NaN; 50];
            [closedLon, closedLat] = ulmo.region.geometry.closecoastline(lon, lat);
            t.verifyEqual(closedLon, [10; 12; 14; 10]);
            t.verifyEqual(closedLat, [50; 52; 50; 50]);
        end

        function anchorThresholds(t)
            % Interpolate at 1 degree of crosswise change and keep the repeated endpoint.
            xy = [0 0; 6 1];
            expected = [0 0; 1.2 0.2; 2.4 0.4; 3.6 0.6; 4.8 0.8; 6 1; 6 1];
            t.verifyEqual(ulmo.region.geometry.addanchors(xy), expected, 'AbsTol', 1e-12);

            % Leave 5-degree segments and changes over 1 degree in both axes alone.
            short = [0 0; 5 0; 5 5; 11 6.1; 12.1 13];
            t.verifyEqual(ulmo.region.geometry.addanchors(short), short);
        end

        function anchorSeparateSegments(t)
            % Keep the separator and return columns for row-vector inputs.
            xy = [0 0; 0 6; NaN NaN; 20 10; 24 10];
            expected = [zeros(6, 1), linspace(0, 6, 6).'; xy(2:end, :)];
            [lon, lat] = ulmo.region.geometry.addanchors(xy(:, 1).', xy(:, 2).');
            t.verifyEqual([lon lat], expected, 'AbsTol', 1e-12);
            t.verifyEqual(ulmo.region.geometry.addanchors(xy.'), expected, 'AbsTol', 1e-12);
        end

        function anchorPolygon(t)
            % Retain the hole and the polygon output when adding vertices.
            outer = polyshape([0 0; 0 12; 12 12; 12 0]);
            hole = polyshape([4 4; 4 8; 8 8; 8 4]);
            p = subtract(outer, hole);
            anchored = ulmo.region.geometry.addanchors(p);
            t.verifyClass(anchored, 'polyshape');
            t.verifyGreaterThan(size(anchored.Vertices, 1), size(p.Vertices, 1));
            t.verifyEqual(anchored.NumHoles, 1);
            t.verifyEqual(area(anchored), area(p), 'AbsTol', 1e-12);
            t.verifyEqual(ulmo.region.geometry.addanchors(hole), hole);
        end

        function polygonCoordinateOutputs(t)
            % Only the combined output shifts longitudes and adds anchors.
            vertices = [-8 0; -8 2; -2 2; -2 0; -8 0];
            p = polyshape(vertices);
            [xy, lon, lat] = ulmo.region.geometry.poly2xy(p);
            t.verifyEqual(xy, vertices + [360 0]);
            t.verifyEqual(lon, vertices(:, 1));
            t.verifyEqual(lat, vertices(:, 2));

            [anchored, lon, lat] = ulmo.region.geometry.poly2xy(p, AddAnchors = true);
            top = [linspace(352, 358, 6).', 2 * ones(6, 1)];
            bottom = [linspace(358, 352, 6).', zeros(6, 1)];
            expected = [352 0; top; 358 2; bottom; 352 0];
            t.verifyEqual(anchored, expected, 'AbsTol', 1e-12);
            t.verifyEqual(lon, vertices(:, 1));
            t.verifyEqual(lat, vertices(:, 2));
        end

        function polygonDuplicateVertices(t)
            % Keep duplicates in the separate columns and preserve the seam crossing.
            vertices = [358 0; 358 3; 358 3; 362 3; 362 0];
            p = polyshape(vertices, Simplify = false);
            [xy, lon, lat] = ulmo.region.geometry.poly2xy(p, AddAnchors = false);
            t.verifyEqual(xy, vertices([1 2 4 5 1], :));
            t.verifyEqual(lon, vertices([1 2 3 4 5 1], 1));
            t.verifyEqual(lat, vertices([1 2 3 4 5 1], 2));
        end

        function singleOutline(t)
            % Joining one outline must preserve the final vertex without a separator.
            xy = [10 50; 12 52; 14 50; 10 50];
            t.verifyEqual(ulmo.region.geometry.splitxy(xy), {xy});
            t.verifyEqual(ulmo.region.geometry.joinxy({xy}), xy);
        end

        function consecutiveDuplicates(t)
            % Keep the closing vertex and the same point across a segment break.
            outline = [10 50; 12 52; 14 50; 10 50];
            xy = [outline([1 1 2 2 2 3 4 4], :); NaN NaN; outline];
            expected = [outline; NaN NaN; outline];
            t.verifyEqual(ulmo.region.geometry.removeduplicatevertices(xy), expected);
        end

        function twoVertexSegment(t)
            % Two rows still describe two [longitude, latitude] pairs.
            xy = [30 40; 35 45];
            t.verifyEqual(ulmo.region.geometry.removeduplicatevertices(xy), xy);
            fine = ulmo.region.geometry.bezier(xy, 3);
            t.verifyEqual(fine([1 end], :), xy, 'AbsTol', 1e-12);
        end

        function vertexInputForms(t)
            % Accept coordinate rows, separate vectors and polygon vertices.
            xy = [10 50; 12 52; 12 52; 14 50];
            expected = xy([1 2 4], :);
            t.verifyEqual(ulmo.region.geometry.removeduplicatevertices(xy.'), expected);
            [x, y] = ulmo.region.geometry.removeduplicatevertices(xy(:, 1).', xy(:, 2));
            t.verifyEqual([x y], expected);
            p = polyshape(expected);
            t.verifyEqual(ulmo.region.geometry.removeduplicatevertices(p), p.Vertices);
        end

        function interpolateSeparateOutlines(t)
            % Interpolate each outline independently after removing repeated vertices.
            first = [10 50; 12 52; 14 50; 10 50];
            second = [30 40; 35 45; 34 39; 30 40];
            xy = [first([1 2 2 3 4], :); NaN NaN; second];
            fine = ulmo.region.geometry.bezier(xy, 3);
            t.verifySize(fine, [25 2]);
            t.verifyEqual(fine(1:12, :), ulmo.region.geometry.bezier(first, 3));
            t.verifyTrue(all(isnan(fine(13, :))));
            t.verifyEqual(fine(14:end, :), ulmo.region.geometry.bezier(second, 3));
            t.verifyEqual(fine([1 12 14 25], :), [first([1 end], :); second([1 end], :)], ...
                'AbsTol', 1e-12);
        end

        function rowCoordinates(t)
            % Retain support for segments stored as rows of coordinate values.
            x = [10 12 14];
            y = [50 52 50];
            t.verifyEqual(ulmo.region.geometry.joinxy({[x; y]}), [x.', y.']);
            t.verifyEqual(ulmo.region.geometry.joinxy({x; x}), [x.'; NaN; x.']);
        end
    end
end
