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

        function singleOutline(t)
            % Joining one outline must preserve the final vertex without a separator.
            xy = [10 50; 12 52; 14 50; 10 50];
            t.verifyEqual(ulmo.region.geometry.splitxy(xy), {xy});
            t.verifyEqual(ulmo.region.geometry.joinxy({xy}), xy);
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
