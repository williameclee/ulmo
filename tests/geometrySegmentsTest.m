%% GEOMETRYSEGMENTSTEST - Checks vertex order and separators in curve segments.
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
