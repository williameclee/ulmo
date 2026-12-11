%% REGIONSPECSTEST - Checks positional boundary arguments and their normalised specification.
classdef regionspecsTest < matlab.unittest.TestCase
    methods (Test)
        function defaultArguments(t)
            [spec, upscale, buf, inclination, moreBuf] = ulmo.region.regionspecs('gulf');
            t.verifyEmpty(upscale);
            t.verifyEqual(buf, 0);
            t.verifyEqual(inclination, [-90 90]);
            t.verifyEmpty(moreBuf);
            t.verifyEqual(spec, {"gulf", 'Upscale', [], 'Buffer', 0, ...
                'Inclang', [-90 90], 'MoreBuffer', moreBuf});
        end

        function stringNamesSelectExistingCacheFiles(t)
            [spec, ~, ~, ~, buffers] = ulmo.region.regionspecs("gulf", ...
                'MoreBuffer', {"earthquakes", 2, 'Pacific', 1});
            t.verifyEqual(ulmo.region.regionspecs(spec), spec);
            legacyBuffers = {'earthquakes', 2, 'pacific', 1};
            t.verifyEqual(dataattrchar(0, 0, 90, buffers), dataattrchar(0, 0, 90, legacyBuffers));
            t.verifyEqual(oceanfilename(spec{1}, 'MoreBuffers', buffers), ...
                oceanfilename('gulf', 'MoreBuffers', legacyBuffers));
        end

        function northPacificEarthquakeBuffer(t)
            % Both buffer-name types must exclude the same North Pacific cells.
            legacyBuffers = {'earthquakes', 2};
            [~, ~, ~, ~, buffers] = ulmo.region.regionspecs("npacific", MoreBuffer=legacyBuffers);
            [~, legacy] = ulmo.region.npacific(Buffer=1, MoreBuffers=legacyBuffers, ...
                ForceNew=true, SaveData=false, BeQuiet=true);
            [~, actual] = ulmo.region.npacific(Buffer=1, MoreBuffers=buffers, ...
                ForceNew=true, SaveData=false, BeQuiet=true);

            t.verifyFalse(isinterior(actual, 129.625, 39.125));
            t.verifyEqual(actual, legacy);
        end

        function positionalAndCellArguments(t)
            % Drop zero widths, keep the last duplicate and sort by region name.
            args = {"gulf", 2, 3, 60, {"Pacific", 1, 'indian', 2, 'Gulf', 0, 'pacific', 4}};
            buffers = {"indian", 2, "pacific", 4};
            spec = {"gulf", 'Upscale', 2, 'Buffer', 3, 'Inclang', [-60 60], 'MoreBuffer', buffers};
            expected = {spec, 2, 3, [-60 60], buffers};
            positional = cell(1, 5);
            asCell = cell(1, 5);
            [positional{:}] = ulmo.region.regionspecs(args{:});
            [asCell{:}] = ulmo.region.regionspecs(args);
            t.verifyEqual(positional, expected);
            t.verifyEqual(asCell, expected);
        end
    end
end
