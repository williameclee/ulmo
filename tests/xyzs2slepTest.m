%% XYZS2SLEPTEST - Verifies harmonic conventions, masked fits, design reuse and propagated errors.
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

classdef xyzs2slepTest < matlab.unittest.TestCase
    properties
        Polygon = [340 -25; 380 -20; 375 30; 345 20; 340 -25]
        Lon
        Lat
        Basis
        Eigenvalues
        ShannonNumber
    end

    methods (TestClassSetup)
        function setup(testCase)
            fixtures = fullfile(fileparts(mfilename('fullpath')), 'fixtures');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fixtures));
            root = tempname;
            mkdir(root);
            testCase.addTeardown(@() rmdir(root, 's'));
            original = getenv('IFILES');
            testCase.addTeardown(@() setenv('IFILES', original));
            setenv('IFILES', root);
            isolateWorkerIfiles(testCase, root);

            for folder = ["GLMALPHA", "KERNELC", "KERNELCP", "SDWCAP", "GLMALPHAPTO", "LEGENDRE", "DLMB"]
                mkdir(fullfile(root, folder));
            end

            % Bravo generates unused default points even with explicit inputs.
            % Give that path its radius constant without reading production data.
            constants = fullfile(root, 'EARTHMODELS', 'CONSTANTS');
            mkdir(constants);
            Earth.Radius = 6371000;
            save(fullfile(constants, 'Earth.mat'), 'Earth');
            originalRng = rng;
            testCase.addTeardown(@() rng(originalRng));
            % Deterministic, non-gridded points including the longitude seam
            % and locations outside the concentration region.
            k = (1:80)';
            testCase.Lon = mod(round(k * 137.507764), 360);
            testCase.Lat = round(asind(-0.95 + 1.9 * (k - 0.5) / 80));
            [testCase.Basis, V, testCase.ShannonNumber] = ...
                ulmo.slepian.glmalpha(testCase.Polygon, 3, 'BeQuiet', true);
            % The gridded fit returns one eigenvalue per row of coefficients.
            testCase.Eigenvalues = V.';
        end
    end

    methods (Test)
        function projectsTiedSuppliedModesInInputOrder(t)
            G = t.Basis(:, [3 4 1 2]);
            G(:, 1) = -G(:, 1);
            V = [0.4; 0.05; 0.9; 0.4];
            x = (1:16).' / 16;
            [c, v, n, g] = plm2slep_new(t.toPlm(x), t.Polygon, 3, ...
                GVN = {G, V, sum(V)}, J = "Shannon+ties", Format = "traditional");
            t.verifyEqual({g, v, n}, {G(:, [1 3 4]), V([1 3 4]), sum(V)});
            t.verifyEqual(c, g.' * x, AbsTol = 1e-13);
            [~, values, shannon, ~, design] = xyzs2slep(cosd(t.Lat), t.Lon, t.Lat, ...
                t.Polygon, 3, GVN = {G, V, sum(V)}, truncation = "Shannon+ties");
            t.verifyEqual({design.GVN{1}, values, shannon}, {g, v, n});
        end

        function synthesisRecovery(testCase)
            J = 6;
            c = (1:J)' / 7;
            data = testCase.synthesize(testCase.Basis(:, 1:J) * c);
            [actual, V, N, fit, design] = xyzs2slep( ...
                data, testCase.Lon, testCase.Lat, testCase.Polygon, 3, truncation = J);
            testCase.verifyEqual(actual, c, 'AbsTol', 2e-11);
            testCase.verifyEqual(V, testCase.Eigenvalues(1:J), 'AbsTol', 1e-12);
            testCase.verifyEqual(N, testCase.ShannonNumber);
            testCase.verifyEqual([fit.nObs fit.rank], [80 J]);
            testCase.verifyEqual(fit.condNum, cond(design.A), 'AbsTol', 1e-12);
            testCase.verifyEqual(design.A * actual, data, 'AbsTol', 2e-11);
            testCase.verifyLessThan(fit.residualRms, 2e-11);
            % Existing coefficient projection independently checks ordering.
            lmcosi = testCase.toPlm(testCase.Basis(:, 1:J) * c);
            inverse = slep2plm_new(c, testCase.Polygon, 3, 0, 0, 0, J);
            testCase.verifyEqual(inverse, lmcosi, 'AbsTol', 2e-12);
            projected = plm2slep_new(lmcosi, testCase.Polygon, 3, 'BeQuiet', true);
            testCase.verifyEqual(actual, projected(1:J), 'AbsTol', 2e-11);
        end

        function transformRegionForms(testCase)
            % Reuse the same degree-3 basis for projection and reconstruction.
            regionName = "xyzs2slepregionfixture";
            region = ulmo.GeoRegion(regionName);
            lmcosi = testCase.toPlm((1:16)' / 16);
            expected = plm2slep_new(lmcosi, region, 3);
            for spec = {char(regionName), regionName, {regionName, 0}, region}
                c = plm2slep_new(lmcosi, spec{1}, 3);
                testCase.verifyEqual(c, expected, AbsTol=2e-12);
                c = plm2slep_new(lmcosi, region=spec{1}, L=3);
                testCase.verifyEqual(c, expected, AbsTol=2e-12);
                recovered = slep2plm_new(c, region=spec{1}, L=3, Truncation=16);
                testCase.verifyEqual(recovered, lmcosi, AbsTol=2e-12);
            end

            % The constructor's explicit Upscale must override the transform default.
            configured = ulmo.GeoRegion(regionName, Upscale=4, Buffer=2);
            c = plm2slep_new(lmcosi, {regionName, 2}, 3, Upscale=3, MoreRegionSpecs={'Upscale', 4});
            cache = fullfile(getenv('IFILES'), 'GLMALPHA', ['GLMALPHA-', configured.Id, '-L3.nc']);
            testCase.verifyTrue(isfile(cache));
            testCase.verifyEqual(slep2plm_new(c, configured, 3, Truncation=16), lmcosi, AbsTol=2e-12);
            c = plm2slep_new(lmcosi, {regionName, 'Upscale', 4, 'Buffer', 2}, 3);
            testCase.verifyEqual(slep2plm_new(c, configured, 3, Truncation=16), lmcosi, AbsTol=2e-12);

            unknown = 'MATLAB:InputParser:UnmatchedParameter';
            testCase.verifyError(@() plm2slep_new(lmcosi, region, 3, BeQuiet=true, Domain=region), unknown);
            testCase.verifyError(@() slep2plm_new(c, region, 3, BeQuiet=true, Domain=region), unknown);
            testCase.verifyError(@() plm2slep_new(lmcosi, region, 3, BeQuiet=true, MoreDomainSpecs={}), unknown);
        end

        function transformCapForms(testCase)
            % An omitted radius selects the north-polar cap. A vector rotates it.
            lmcosi = testCase.toPlm((1:16)' / 16);
            north = plm2slep_new(lmcosi, L=3);
            testCase.verifyEqual(north, plm2slep_new(lmcosi, 30, 3), AbsTol=2e-12);
            cap = [30, 84, 73, 12];
            rotated = plm2slep_new(lmcosi, cap(1), 3, cap(2), cap(3), cap(4));
            for spec = {cap, cap.'}
                testCase.verifyEqual(plm2slep_new(lmcosi, spec{1}, 3), rotated, AbsTol=2e-12);
            end
            testCase.verifyGreaterThan(norm(rotated - north), 1e-3);
            testCase.verifyError(@() plm2slep_new(lmcosi, cap(1:3), 3), 'ULMO:plm2slep:InvalidCap');
        end

        function selectedCapTransforms(t)
            % Compare polar and rotated caps with their own full projections.
            x = (1:16).' / 16;
            plm = t.toPlm(x);
            for angles = {[0 0 0], [84 73 12]}
                args = [{60, 3}, num2cell(angles{1})];
                [full, V, N, G] = plm2slep_new(plm, args{:}, BeQuiet = true);
                [native, values] = plm2slep_new(plm, args{:}, ...
                    NoSort = true, J = 16, BeQuiet = true);
                [sorted, idxs] = sort(values, 'descend');
                t.verifyEqual(V, sorted);
                t.verifyEqual(full, native(idxs), AbsTol = 1e-13);

                J = round(N);
                [c, v, n, g] = plm2slep_new(plm, args{:}, J = "Shannon", BeQuiet = true);
                t.verifyEqual({v, n, g}, {V(1:J), N, G(:, 1:J)});
                t.verifyEqual(c, full(1:J), AbsTol = 1e-13);
                [recovered, v, n] = slep2plm_new(c, args{:}, Truncation = J);
                t.verifyEqual({v, n}, {V, N});
                t.verifyEqual(recovered, t.toPlm(g * c), AbsTol = 1e-13);
            end
            for request = {1, "Shannon", "Shannon+ties"}
                t.verifyError(@() plm2slep_new(plm, [60 84 73 12], 3, ...
                    NoSort = true, J = request{1}), 'ULMO:plm2slep:UnsortedCapTruncation');
            end
        end

        function selectsBeforeLowPassRotation(t)
            % Compare both transforms with upstream modes, including their signs.
            args = {60, 3, -72.5, 136, -31};
            [G, V, ~, ~, N] = glmalphapto(args{:});
            [V, idxs] = sort(V, 'descend');
            G = G(:, idxs);
            x = (1:16).' / 16;
            plm = t.toPlm(x);
            polar = ulmo.slepian.glmalpha(60, 3, BeQuiet = true, Truncation = 1);
            t.assertSize(polar, [16 1]);
            reads = recordNcReads(t, "netcdf.getVar");
            [c, v, n, g] = plm2slep_new(plm, args{:}, J = 2, BeQuiet = true);
            t.verifyEqual({v, n, g}, {V(1:2), N, G(:, 1:2)});
            t.verifyEqual(c, g.' * x, AbsTol = 1e-13);
            expected = t.toPlm(g * c);
            t.verifyEqual(slep2plm_new(c, args{:}, Truncation = 2), expected, AbsTol = 1e-13);
            % Each transform reads just the two selected columns.
            slabs = reads.slabs("slep_basis");
            t.verifyEqual(slabs, repmat({{[1 1], [16 1]}, {[1 5], [16 1]}}, 1, 2));

            J = round(N);
            c = G(:, 1:J).' * x;
            [field, v, n, count] = slep2plm_new(c, args{:});
            t.verifyEqual({v, n, count}, {V, N, J});
            t.verifyEqual(field, t.toPlm(G(:, 1:J) * c), AbsTol = 1e-13);
            t.verifyEqual(slep2plm_new(c, args{:}), field);
        end

        function preservesRotatedBandPassModes(t)
            % SDWCAP and direct quadrature can give different signs and ranks.
            args = {60, [2 3], 84, 73, 12};
            [G, V, ~, ~, N] = glmalphapto(args{:});
            [V, idxs] = sort(V, 'descend');
            ids = idxs(1:round(N));
            x = (1:16).' / 16;
            [c, v, n, g] = plm2slep_new(t.toPlm(x), args{:}, J = "Shannon", BeQuiet = true);
            t.verifyEqual({v, n, g}, {V(1:numel(ids)), N, G(:, ids)});
            t.verifyEqual(c, g.' * x, AbsTol = 1e-13);
            keep = V >= V(round(N));
            [~, v, n, g] = plm2slep_new(t.toPlm(x), args{:}, J = "Shannon+ties", BeQuiet = true);
            t.verifyEqual({v, n, g}, {V(keep), N, G(:, idxs(keep))});
        end

        function cachedBandPassCapProjection(t)
            % Compute fields and propagated uncertainties from the full native basis.
            args = {60, [2 3], 'BeQuiet', true};
            [G, V, N] = ulmo.slepian.glmalpha(args{:}, SortByConcentration = false);
            [~, idxs] = sort(V, 'descend');
            ids = idxs(1:round(N));
            x = reshape(1:32, 16, 2) / 32;
            fields = cat(3, t.toPlm(x(:, 1)), t.toPlm(x(:, 2)));
            args = [args, {'J', 'Shannon', 'Format', 'traditional'}];
            [c, v, n, g] = plm2slep_new(fields, args{:});
            sigma = plm2slep_new(fields, args{:}, IsError = true);
            t.verifyEqual({g, v, n}, {G(:, ids), V(ids), N});
            t.verifyEqual(c, G(:, ids).' * x, AbsTol = 1e-13);
            t.verifyEqual(sigma, sqrt((G(:, ids) .^ 2).' * x .^ 2), AbsTol = 1e-13);
        end

        function suppliedHarmonicModesAndErrors(t)
            % Keep the supplied order and signs for both fields and uncertainties.
            G = t.Basis(:, [3 1 2]);
            G(:, 1) = -G(:, 1);
            V = [0.3; 0.9; 0.6];
            args = {t.Polygon, 3, 'GVN', {G, V, 1.8}, 'Format', 'traditional'};
            x = reshape(1:32, 16, 2) / 32;
            fields = cat(3, t.toPlm(x(:, 1)), t.toPlm(x(:, 2)));
            [c, v, n, g] = plm2slep_new(fields, args{:}, J = "Shannon");
            t.verifyEqual({g, v, n}, {G(:, 1:2), V(1:2), 1.8});
            t.verifyEqual(c, g.' * x, AbsTol = 1e-13);
            sigma = plm2slep_new(fields, args{:}, J = 2, IsError = true);
            t.verifyEqual(sigma, sqrt((g .^ 2).' * (x .^ 2)), AbsTol = 1e-13);
            t.verifyEqual(plm2slep_new(fields, args{:}), G.' * x, AbsTol = 1e-13);
            retained = t.verifyWarning(@() plm2slep_new(fields, args{:}, J = 4), ...
                'ULMO:resolveSlepianModeCount:InsufficientModes');
            t.verifyEqual(retained, G.' * x, AbsTol = 1e-13);
        end

        function synthesisGridUsesInverseTransform(testCase)
            % Check the grid, coordinates and basis diagnostics at the same truncation.
            c = (1:16)' / 16;
            name = "xyzs2slepregionfixture";
            [harmonics, expectedV, expectedN] = slep2plm_new(c, name, 3, Truncation=5);
            [expected, expectedLon, expectedLat] = plm2xyz(harmonics, 10, BeQuiet=true);
            [grid, lon, lat, V, N] = slep2xyz(c, name, 3, 10, 5, BeQuiet=true);
            testCase.verifyEqual(grid, expected, AbsTol=2e-12);
            testCase.verifyEqual({lon, lat, V, N}, {expectedLon, expectedLat, expectedV, expectedN});
        end

        function gridRequiresBasisDegree(testCase)
            % Four retained degree-3 modes have the same count as a full degree-1 basis.
            c = (1:4)' / 16;
            testCase.verifyError(@() slep2xyz(c, "xyzs2slepregionfixture", MeshSize=10, Truncation=4), ...
                'ULMO:slep2xyz:MissingDegree');
        end

        function noisyLeastSquaresAndBlocks(testCase)
            J = 5;
            A = zeros(80, J);

            for j = 1:J
                A(:, j) = testCase.synthesize(testCase.Basis(:, j));
            end

            data = A * (1:J)' + 0.02 * cos((1:80)');
            expected = A \ data;
            actual = xyzs2slep(data', testCase.Lon', testCase.Lat', testCase.Polygon, 3, ...
                truncation = J, blockSize = 7);
            testCase.verifyEqual(actual, expected, 'AbsTol', 2e-11);
            other = xyzs2slep(data, testCase.Lon + 720, testCase.Lat, testCase.Polygon, 3, ...
                truncation = J, blockSize = 200);
            testCase.verifyEqual(actual, other, 'AbsTol', 2e-11);
        end

        function analyticOffGridHarmonics(testCase)
            lon = testCase.Lon + 0.12345;
            lat = testCase.Lat + 0.23456;
            data = 2 + sqrt(3) * (0.3 * sind(lat) + 0.7 * cosd(lat) .* cosd(lon) ...
                - 0.4 * cosd(lat) .* sind(lon));
            lmcosi = testCase.toPlm(zeros(16, 1));
            lmcosi(1, 3) = 2;
            lmcosi(2, 3) = 0.3;
            lmcosi(3, 3:4) = [0.7 -0.4];
            expected = plm2slep_new(lmcosi, testCase.Polygon, 3, 'BeQuiet', true);
            actual = xyzs2slep(data, lon, lat, testCase.Polygon, 3, truncation = 16, blockSize = 1);
            testCase.verifyEqual(actual, expected, 'AbsTol', 2e-11);
        end

        function defaultTruncation(testCase)
            [C, ~, N] = xyzs2slep(ones(80, 1), testCase.Lon, testCase.Lat, testCase.Polygon, 3);
            testCase.verifyEqual(size(C, 1), max(1, round(N)));
        end

        function suppliedBasisTruncation(testCase)
            args = {testCase.Lon, testCase.Lat, testCase.Polygon, 3};
            data = cosd(testCase.Lat);
            V = testCase.Eigenvalues;
            G = testCase.Basis;
            fullBasis = {G, V, testCase.ShannonNumber};
            [expected, expectedV] = xyzs2slep(data, args{:});
            [actual, actualV] = xyzs2slep(data, args{:}, GVN = fullBasis);
            testCase.verifyEqual(actual, expected, 'AbsTol', 2e-12);
            testCase.verifyEqual(actualV, expectedV);
            % Explicit truncation can select all modes of the full basis.
            allModes = xyzs2slep(data, args{:}, GVN = fullBasis, truncation = 16);
            testCase.verifySize(allModes, [16 1]);
            % The Shannon default applies to a subset in its supplied order.
            retained = {G(:, [3 1 2]), V([3 1 2]), testCase.ShannonNumber};
            [~, subsetV] = xyzs2slep(data, args{:}, GVN = retained);
            [~, firstV] = xyzs2slep(data, args{:}, GVN = retained, truncation = 1);
            testCase.verifyEqual(subsetV, retained{2}(1:numel(expectedV)));
            testCase.verifyEqual(firstV, retained{2}(1));
        end

        function missingAndInvalidInputs(testCase)
            data = ones(80, 1); data(3) = NaN;
            lon = testCase.Lon; lon(5) = NaN;
            testCase.verifyError(@() xyzs2slep(data, lon, testCase.Lat, testCase.Polygon, 3), ...
                'ULMO:xyzs2slep:MissingObservation');
            [~, ~, ~, fit, design] = xyzs2slep(data, lon, testCase.Lat, testCase.Polygon, 3, missingPolicy = "omit");
            testCase.verifyEqual(fit.nObs, 78);
            testCase.verifyTrue(all(isnan(design.A(5, :))));
            testCase.verifyError(@() xyzs2slep([1 2], 1, [0 0], 30, 1), 'ULMO:xyzs2slep:ObservationSize');
            testCase.verifyError(@() xyzs2slep(1, 0, 91, 30, 1), 'ULMO:xyzs2slep:InvalidObservation');
            testCase.verifyError(@() xyzs2slep(Inf, 0, 0, 30, 1, missingPolicy = "omit"), 'ULMO:xyzs2slep:InvalidObservation');
            testCase.verifyError(@() xyzs2slep(NaN, 0, 0, 30, 1, missingPolicy = "omit"), 'ULMO:xyzs2slep:ObservationSize');
            testCase.verifyError(@() xyzs2slep([1 2], [0 1], [0 1], 30, 1, truncation = 3), 'ULMO:xyzs2slep:InvalidTruncation');
        end

        function rankAndExactlyDetermined(testCase)
            testCase.verifyError(@() xyzs2slep(ones(10, 1), zeros(10, 1), zeros(10, 1), ...
                testCase.Polygon, 3, truncation = 3), 'ULMO:xyzs2slep:RankDeficient');
            J = 4;
            data = testCase.synthesize(testCase.Basis(:, 1:J) * (1:J)');
            [actual, ~, ~, fit] = xyzs2slep(data(1:J), ...
                testCase.Lon(1:J), testCase.Lat(1:J), testCase.Polygon, 3, truncation = J);
            testCase.verifyEqual(actual, (1:J)', 'AbsTol', 2e-10);
            testCase.verifyEqual(fit.nObs - fit.rank, 0);
            testCase.verifyError(@() xyzs2slep(data, testCase.Lon, testCase.Lat, ...
                testCase.Polygon, 3, truncation = J, rankTolerance = 0.999), 'ULMO:xyzs2slep:RankDeficient');
        end

        function geographicalRegionTopology(testCase)
            region = ulmo.GeoRegion('xyzs2slepregionfixture');
            xy = region.Lonlat;
            testCase.verifyEqual(sum(isnan(xy(:, 1))), 2);
            [G, ~] = ulmo.slepian.glmalpha(region, 3, 'BeQuiet', true);
            c = (1:5)' / 3;
            data = testCase.synthesize(G(:, 1:5) * c);
            actual = xyzs2slep(data, testCase.Lon, testCase.Lat, region, 3, truncation = 5);
            testCase.verifyEqual(actual, c, 'AbsTol', 2e-11);
            byName = xyzs2slep(data, testCase.Lon, testCase.Lat, 'xyzs2slepregionfixture', 3, truncation = 5);
            byCell = xyzs2slep(data, testCase.Lon, testCase.Lat, {'xyzs2slepregionfixture', 0}, 3, truncation = 5);
            testCase.verifyEqual(byName, actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(byCell, actual, 'AbsTol', 2e-11);
            % Verify that the actual kernel excludes the island and includes
            % the disconnected component, rather than only a bounding box.
            [~, ~, actualN] = ulmo.slepian.glmalpha(region, 3, 'BeQuiet', true);
            [~, ~, outerN] = ulmo.slepian.glmalpha(xy(1:5, :), 3, 'BeQuiet', true);
            [~, ~, holeN] = ulmo.slepian.glmalpha(xy(7:11, :), 3, 'BeQuiet', true);
            [~, ~, islandN] = ulmo.slepian.glmalpha(xy(13:17, :), 3, 'BeQuiet', true);
            testCase.verifyEqual(actualN, outerN - holeN + islandN, 'AbsTol', 2e-3);
        end

        function absentUncertainty(testCase)
            [~, ~, ~, fit] = xyzs2slep(cos((1:80)'), testCase.Lon, testCase.Lat, ...
                testCase.Polygon, 3, truncation = 4, uncertaintyOutput = "covariance");
            testCase.verifyEmpty(fit.coeffCov);
            testCase.verifyEmpty(fit.coeffStds);
            testCase.verifyEqual(fit.uncSrc, "none");
        end

        function standardDeviationAndDiagonalCovariance(testCase)
            J = 4;
            A = testCase.designMatrix(J);
            data = A * (1:J)' + 0.1 * sin((1:80)');
            sigma = linspace(0.2, 0.8, 80)';
            [Q, R] = qr(A ./ sigma, 0);
            expected = R \ (Q.' * (data ./ sigma));
            Rinv = R \ eye(J);
            expdCov = Rinv * Rinv.';
            [actual, cov, se, source, fitted, residual] = ...
                testCase.fitUncertainty(data, J, dataStd = sigma');
            testCase.verifyEqual(actual, expected, 'AbsTol', 2e-11);
            testCase.verifyEqual(cov, expdCov, 'AbsTol', 2e-12);
            testCase.verifyEqual(se, sqrt(diag(cov)), 'AbsTol', 1e-14);
            testCase.verifyEqual(source, "dataStd");
            [scaledFit, scaledCov] = testCase.fitUncertainty(data, J, dataStd = 3 * sigma);
            testCase.verifyEqual(scaledFit, actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(scaledCov, 9 * cov, 'AbsTol', 2e-12);
            [scaledFit, scaledCov] = testCase.fitUncertainty(3 * data, J, dataStd = 3 * sigma);
            testCase.verifyEqual(scaledFit, 3 * actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(scaledCov, 9 * cov, 'AbsTol', 2e-12);
            testCase.verifyEqual(fitted, A * actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(residual, data - fitted, 'AbsTol', 1e-14);
            [diagonalFit, diagonalCov, ~, diagonalSource] = ...
                testCase.fitUncertainty(data, J, dataCovariance = diag(sigma .^ 2));
            testCase.verifyEqual(diagonalFit, actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(diagonalCov, cov, 'AbsTol', 2e-12);
            testCase.verifyEqual(diagonalSource, "dataCovariance");
            uniform = testCase.fitUncertainty(data, J, dataStd = 0.4 * ones(80, 1));
            testCase.verifyEqual(uniform, A \ data, 'AbsTol', 2e-11);
        end

        function correlatedCovarianceAndScaling(testCase)
            J = 5;
            A = testCase.designMatrix(J);
            data = A * (1:J)' + sin((1:80)');
            covData = toeplitz(0.6 .^ (0:79));
            factor = chol(covData, 'lower');
            B = factor \ A;
            [Q, R] = qr(B, 0);
            expected = R \ (Q.' * (factor \ data));
            Rinv = R \ eye(J);
            [actual, cov] = testCase.fitUncertainty(data, J, dataCovariance = covData);
            testCase.verifyEqual(actual, expected, 'AbsTol', 2e-11);
            testCase.verifyEqual(cov, Rinv * Rinv.', 'AbsTol', 2e-12);
            [~, ~, ~, fit] = xyzs2slep(data, testCase.Lon, ...
                testCase.Lat, testCase.Polygon, 3, truncation = J, dataCovariance = covData);
            testCase.verifyEqual(fit.rank, J);
            testCase.verifyEqual(fit.condNum, cond(B), 'AbsTol', 2e-11);
            [scaledFit, scaledCov] = testCase.fitUncertainty(data, J, dataCovariance = 9 * covData);
            testCase.verifyEqual(scaledFit, actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(scaledCov, 9 * cov, 'AbsTol', 2e-12);
            [scaledFit, scaledCov] = testCase.fitUncertainty(3 * data, J, dataCovariance = 9 * covData);
            testCase.verifyEqual(scaledFit, 3 * actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(scaledCov, 9 * cov, 'AbsTol', 2e-12);
            % Roundoff-level asymmetry is explicitly averaged, not treated
            % as a request to use just one triangular half.
            nearlySymmetric = covData;
            nearlySymmetric(1, 2) = nearlySymmetric(1, 2) + eps;
            [roundoffFit, roundoffCov] = testCase.fitUncertainty(data, J, dataCovariance = nearlySymmetric);
            testCase.verifyEqual(roundoffFit, actual, 'AbsTol', 2e-11);
            testCase.verifyEqual(roundoffCov, cov, 'AbsTol', 2e-12);
        end

        function residualVarianceIsExplicit(testCase)
            J = 3;
            A = testCase.designMatrix(J);
            data = A * (1:J)' + 0.2 * cos((1:80)');
            [actual, covariance, ~, source, ~, residual] = ...
                testCase.fitUncertainty(data, J, estimateNoiseVariance = true);
            [~, R] = qr(A, 0);
            inverseR = R \ eye(J);
            expected = sum(residual .^ 2) / (80 - J) * (inverseR * inverseR.');
            testCase.verifyEqual(actual, A \ data, 'AbsTol', 2e-11);
            testCase.verifyEqual(covariance, expected, 'AbsTol', 2e-12);
            testCase.verifyEqual(source, "estimatedIid");
            [~, knownCov] = testCase.fitUncertainty(data, J, dataStd = ones(80, 1));
            [~, differentResidualCov] = testCase.fitUncertainty(20 * data, J, dataStd = ones(80, 1));
            testCase.verifyEqual(knownCov, differentResidualCov);
            testCase.verifyEqual(knownCov, inverseR * inverseR.', 'AbsTol', 2e-12);
        end

        function correlatedMissingSubset(testCase)
            J = 3;
            A = testCase.designMatrix(J);
            data = A * (1:J)' + 0.1 * sin((1:80)');
            data([2 8]) = NaN;
            C = toeplitz(0.7 .^ (0:79));
            kept = setdiff((1:80)', [2; 8]);
            [actual, covariance] = testCase.fitUncertainty(data, J, ...
                dataCovariance = C, missingPolicy = "omit");
            factor = chol(C(kept, kept), 'lower');
            [Q, R] = qr(factor \ A(kept, :), 0);
            inverseR = R \ eye(J);
            testCase.verifyEqual(actual, R \ (Q.' * (factor \ data(kept))), 'AbsTol', 2e-11);
            testCase.verifyEqual(covariance, inverseR * inverseR.', 'AbsTol', 2e-12);
            sigma = linspace(1, 2, 80)';
            [actual, covariance] = testCase.fitUncertainty(data, J, ...
                dataStd = sigma, missingPolicy = "omit");
            [Q, R] = qr(A(kept, :) ./ sigma(kept), 0);
            inverseR = R \ eye(J);
            testCase.verifyEqual(actual, R \ (Q.' * (data(kept) ./ sigma(kept))), 'AbsTol', 2e-11);
            testCase.verifyEqual(covariance, inverseR * inverseR.', 'AbsTol', 2e-12);
        end

        function analyticConstantFieldUncertainty(testCase)
            % Degree zero is a constant, so its weighted-mean covariance can
            % be checked by hand without another matrix factorization.
            [c, ~, ~, fit] = ...
                xyzs2slep([2 4], [0 50], [-20 10], 60, 0, dataStd = [1 2], uncertaintyOutput = "covariance");
            testCase.verifyEqual(c, 2.4, 'AbsTol', 1e-13);
            testCase.verifyEqual(fit.coeffCov, 0.8, 'AbsTol', 1e-13);
            [c, ~, ~, fit] = ...
                xyzs2slep([2 4], [0 50], [-20 10], 60, 0, dataCovariance = [1 .5; .5 4], uncertaintyOutput = "covariance");
            testCase.verifyEqual(c, 2.25, 'AbsTol', 1e-13);
            testCase.verifyEqual(fit.coeffCov, 0.9375, 'AbsTol', 1e-13);
        end

        function uncertaintyValidation(testCase)
            base = {ones(80, 1), testCase.Lon, testCase.Lat, testCase.Polygon, 3, 'truncation', 3};
            testCase.verifyError(@() xyzs2slep(base{:}, dataStd = ones(80, 1), dataCovariance = eye(80)), ...
                'ULMO:xyzs2slep:ConflictingUncertainty');
            testCase.verifyError(@() xyzs2slep(base{:}, dataStd = ones(80, 1), estimateNoiseVariance = true), ...
                'ULMO:xyzs2slep:ConflictingUncertainty');
            testCase.verifyError(@() xyzs2slep(base{:}, dataCovariance = eye(80), estimateNoiseVariance = true), ...
                'ULMO:xyzs2slep:ConflictingUncertainty');

            for bad = {1, zeros(80, 1), -ones(80, 1), nan(80, 1), inf(80, 1), ones(8, 10)}
                testCase.verifyError(@() xyzs2slep(base{:}, dataStd = bad{1}), ...
                    'ULMO:xyzs2slep:InvalidDataStd');
            end

            for bad = {eye(79), nan(80), inf(80), ones(80, 80, 2)}
                testCase.verifyError(@() xyzs2slep(base{:}, dataCovariance = bad{1}), ...
                    'ULMO:xyzs2slep:InvalidDataCovariance');
            end

            for bad = {zeros(80), ones(80), -eye(80)}
                testCase.verifyError(@() xyzs2slep(base{:}, dataCovariance = bad{1}), ...
                    'ULMO:xyzs2slep:NonPositiveCovariance');
            end

            asymmetric = eye(80); asymmetric(1, 2) = 0.01;
            testCase.verifyError(@() xyzs2slep(base{:}, dataCovariance = asymmetric), ...
                'ULMO:xyzs2slep:AsymmetricCovariance');
            % Invalid errors remain invalid even on rows omitted from data.
            base{1}(1) = NaN;
            badStd = ones(80, 1); badStd(1) = 0;
            testCase.verifyError(@() xyzs2slep(base{:}, missingPolicy = "omit", dataStd = badStd), ...
                'ULMO:xyzs2slep:InvalidDataStd');
            badCov = eye(80); badCov(1, 1) = NaN;
            testCase.verifyError(@() xyzs2slep(base{:}, missingPolicy = "omit", dataCovariance = badCov), ...
                'ULMO:xyzs2slep:InvalidDataCovariance');
            badCov(1, 1) = -1;
            testCase.verifyError(@() xyzs2slep(base{:}, missingPolicy = "omit", dataCovariance = badCov), ...
                'ULMO:xyzs2slep:NonPositiveCovariance');
        end

        function exactlyDeterminedUncertainty(testCase)
            J = 4;
            A = testCase.designMatrix(J);
            A = A(1:J, :);
            data = A * (1:J)';
            base = {data, testCase.Lon(1:J), testCase.Lat(1:J), testCase.Polygon, 3, 'truncation', J};
            [actual, ~, ~, fit] = ...
                xyzs2slep(base{:}, dataStd = ones(J, 1), uncertaintyOutput = "covariance");
            inverseA = A \ eye(J);
            testCase.verifyEqual(actual, (1:J)', 'AbsTol', 2e-10);
            testCase.verifyEqual(fit.coeffCov, inverseA * inverseA.', 'AbsTol', 2e-10);
            testCase.verifyEqual(fit.nObs - fit.rank, 0);
            testCase.verifyError(@() xyzs2slep(base{:}, estimateNoiseVariance = true), ...
                'ULMO:xyzs2slep:NoiseDegreesOfFreedom');
        end

        function monteCarloCorrelatedPropagation(testCase)
            rng(7123);
            J = 3;
            A = testCase.designMatrix(J);
            C = 0.04 * toeplitz(0.5 .^ (0:79));
            factor = chol(C, 'lower');
            truth = (1:J)' / 10;
            [~, predicted] = testCase.fitUncertainty(A * truth, J, dataCovariance = C);
            draws = 600;
            noise = factor * randn(80, draws);
            recovered = xyzs2slep(A * truth + noise, testCase.Lon, testCase.Lat, ...
                testCase.Polygon, 3, truncation = J, dataCovariance = C);

            empirical = cov(recovered.');
            % Gaussian sample covariance has this elementwise variance.
            tolerance = 6 * sqrt((predicted .^ 2 + diag(predicted) * diag(predicted).') / (draws - 1));
            testCase.verifyLessThanOrEqual(abs(empirical - predicted), tolerance);
            testCase.verifyLessThanOrEqual(abs(mean(recovered, 2) - truth), ...
                6 * sqrt(diag(predicted) / draws));
        end

        function namedDesignInterface(testCase)
            % A previously returned design needs only its original fields.
            d = struct('A', [1; 1], 'lon', [0; 90], 'lat', [0; 0], 'GVN', {{1, 1, 1}});
            vals = [1; 3];
            [c, ~, ~, ~, returned] = xyzs2slep(vals, 'design', d, 'weight', [1; 3]);
            testCase.verifyEqual(c, 2.5, 'AbsTol', 1e-14);
            testCase.verifyEqual(returned, d);

            testCase.verifyError(@() xyzs2slep(vals, d), 'ULMO:xyzs2slep:MissingGeometry');
            testCase.verifyError(@() xyzs2slep(vals, d.lon, d.lat, 60), 'ULMO:xyzs2slep:MissingGeometry');
            testCase.verifyError(@() xyzs2slep(vals, d.lon, d.lat, 60, 0, design = d), ...
                'ULMO:xyzs2slep:InvalidDesign');
            testCase.verifyError(@() xyzs2slep(vals, design = d, GVN = d.GVN), 'ULMO:xyzs2slep:InvalidDesign');
            for request = {1, "Shannon", "all"}
                testCase.verifyError(@() xyzs2slep(vals, design = d, truncation = request{1}), ...
                    'ULMO:xyzs2slep:InvalidDesign');
            end
            testCase.verifyError(@() xyzs2slep(vals, design = rmfield(d, 'A')), 'ULMO:xyzs2slep:InvalidDesign');
        end

        function maskedFieldsAndDesignReuse(testCase)
            % Reorder and flip supplied modes to detect accidental sorting.
            G = testCase.Basis(:, [3 1 2]);
            G(:, 2) = -G(:, 2);
            basis = {G, testCase.Eigenvalues([3 1 2]), testCase.ShannonNumber};
            wghts = cosd(testCase.Lat);
            wghts(9) = 0;
            values = reshape(sin(1:240), 80, 3);
            values(2, [1 3]) = NaN;
            values(5, 2) = NaN;
            [C, V, ~, fit, design] = xyzs2slep(values, testCase.Lon, testCase.Lat, ...
                testCase.Polygon, 3, GVN = basis, truncation = "all", weight = wghts, missingPolicy = "omit");
            testCase.verifyEqual(V, basis{2});
            testCase.verifyEqual(design.GVN, basis);
            testCase.verifyEqual(fit.nObs, [78 78 78]);
            testCase.verifyEmpty(fit.coeffCov);
            testCase.verifyEqual(fit.uncSrc, "none");
            A = testCase.designMatrix(3);
            A = A(:, [3 1 2]);
            A(:, 2) = -A(:, 2);
            testCase.verifyEqual(design.A, A, 'AbsTol', 2e-11);

            for iField = 1:3
                rows = isfinite(values(:, iField)) & wghts > 0;
                w = sqrt(wghts(rows));
                data = values(rows, iField);
                expected = (w .* A(rows, :)) \ (w .* data);
                testCase.verifyEqual(C(:, iField), expected, 'AbsTol', 2e-11);
                testCase.verifyEqual(fit.residualRms(iField), ...
                    norm(w .* (data - A(rows, :) * expected)) / norm(w), 'AbsTol', 2e-11);
                singleFit = xyzs2slep(values(:, iField), design = design, ...
                    weight = 10 * wghts, missingPolicy = "omit");
                testCase.verifyEqual(singleFit, expected, 'AbsTol', 2e-11);
            end
        end

        function geometricWeights(testCase)
            data = [1 NaN; 5 2; NaN 8; 7 6];
            lon = (1:4)'; lat = zeros(4, 1); w = [1; 3; 2; 0];
            [c, ~, ~, ~, design] = xyzs2slep(data(:, 1), lon, lat, 60, 0, ...
                weight = w, missingPolicy = "omit");
            testCase.verifyEqual(c, 4, 'AbsTol', 1e-14);
            testCase.verifyEqual(xyzs2slep(data, design = design, weight = w, missingPolicy = "omit"), ...
                [4 4.4], 'AbsTol', 1e-14);

            for model = {{'dataStd', ones(4, 1)}, {'dataCovariance', eye(4)}, {'estimateNoiseVariance', true}}
                testCase.verifyError(@() xyzs2slep(data, model{1}{:}, design = design, weight = w), ...
                    'ULMO:xyzs2slep:ConflictingUncertainty');
            end

            for bad = {1, -w, [1; 2; NaN; 4], [1; 2; Inf; 4], ones(2)}
                testCase.verifyError(@() xyzs2slep(data, design = design, weight = bad{1}), ...
                    'ULMO:xyzs2slep:InvalidWeight');
            end
        end

        function inadequateEpochCoverage(testCase)
            % The first field is determined. Only field 2 loses support.
            xyz = {testCase.Lon, testCase.Lat, testCase.Polygon, 3};
            vals = ones(80, 2);
            vals(3:end, 2) = NaN;

            try
                xyzs2slep(vals, xyz{:}, truncation = 3, missingPolicy = "omit");
                testCase.assertFail('Expected insufficient coverage.');
            catch exception
                testCase.verifyEqual(exception.identifier, 'ULMO:xyzs2slep:InvalidTruncation');
                testCase.verifySubstring(exception.message, 'Field number 2');
            end

            testCase.verifyError(@() xyzs2slep(vals, xyz{:}, GVN = {1, 1, 1}, ...
                missingPolicy = "omit"), 'ULMO:xyzs2slep:InvalidBasis');
        end

        function samplingUsesOnlyRequiredRows(testCase)
            % Record the evaluator's input coordinates, including across blocks.
            tmp = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            writelines(["function Y = ylm(~, ~, theta, phi, varargin)"
                "writematrix(round(rad2deg(phi(:))), [mfilename('fullpath') '.txt'], 'WriteMode','append');"
                "Y = [ones(1,numel(theta)); zeros(3,numel(theta))];"
                "end"], fullfile(tmp.Folder, 'ylm.m'));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(tmp.Folder));
            log = fullfile(tmp.Folder, 'ylm.txt');
            lon = (1:7)';
            lat = zeros(7, 1);
            lat(7) = NaN;
            % Row 2 never has data, row 4 has zero weight, and row 7 has no latitude.
            data = [1 NaN; NaN NaN; 2 3; 8 9; NaN 4; 5 NaN; 7 3];
            weights = [1; 1; 1; 0; 1; 1; 1];
            args = {lon, lat, 60, 1, 'weight', weights, 'missingPolicy', 'omit', 'blockSize', 2};
            % With four modes and insufficient points, no evaluator call is allowed.
            testCase.verifyError(@() xyzs2slep(data, args{:}, GVN = {eye(4), ones(4, 1), 4}), ...
                'ULMO:xyzs2slep:InvalidTruncation');
            testCase.verifyFalse(isfile(log));
            basis = {[1; 0; 0; 0], 1, 1};
            [c, ~, ~, fit] = xyzs2slep(data, args{:}, GVN = basis);
            testCase.verifyEqual(readmatrix(log), [1; 3; 5; 6]);
            [fullC, ~, ~, fullFit, design] = xyzs2slep(data, args{:}, GVN = basis);
            testCase.verifyEqual(readmatrix(log), [1; 3; 5; 6; (1:6)']);
            testCase.verifySize(design.A, [7 1]);
            testCase.verifyTrue(isnan(design.A(7)));
            testCase.verifyEqual(fullC, c);
            testCase.verifyEqual(fullFit, fit);
            % Later data and weights activate both previously unused rows.
            later = [NaN; 2; NaN; 4; NaN; NaN; NaN];
            reused = xyzs2slep(later, design = design, missingPolicy = "omit");
            testCase.verifyEqual(reused, 3 / sqrt(4 * pi), 'AbsTol', 1e-14);
        end

        function batchUncertaintyMatchesSingleFields(testCase)
            values = reshape(cos(1:240), 80, 3);
            values(1, [1 3]) = NaN;
            values(2:3, 2) = NaN;
            values(7, :) = NaN; % Missing on every epoch, including in the compact solve.

            for model = {{'dataStd', (1:80)'}, {'dataCovariance', toeplitz(0.6 .^ (0:79))}, {'estimateNoiseVariance', true}}
                args = [model{1}, {'missingPolicy', 'omit'}];
                [C, ~, ~, fit, design] = xyzs2slep(values, testCase.Lon, testCase.Lat, ...
                    testCase.Polygon, 3, args{:}, truncation = 4, uncertaintyOutput = "covariance");
                [compactC, ~, ~, compactFit] = xyzs2slep(values, testCase.Lon, testCase.Lat, ...
                    testCase.Polygon, 3, args{:}, truncation = 4, uncertaintyOutput = "covariance");
                testCase.verifyEqual(compactC, C, 'AbsTol', 2e-12);
                testCase.verifyEqual(compactFit.coeffCov, fit.coeffCov, 'AbsTol', 2e-12);

                for iField = 1:3
                    [c, ~, ~, singleFit] = xyzs2slep(values(:, iField), args{:}, ...
                        design = design, uncertaintyOutput = "covariance");
                    testCase.verifyEqual(C(:, iField), c, 'AbsTol', 2e-12);
                    testCase.verifyEqual(fit.coeffCov(:, :, iField), singleFit.coeffCov, 'AbsTol', 2e-12);
                end

                [~, ~, ~, stdOnly] = xyzs2slep(values, args{:}, design = design, uncertaintyOutput = "std");
                testCase.verifyEmpty(stdOnly.coeffCov);
                testCase.verifyEqual(stdOnly.coeffStds, fit.coeffStds);
            end
        end

        function capAndDegreeZero(testCase)
            G = ulmo.slepian.glmalpha(40, 3, Truncation = 4, BeQuiet = true);
            c = (1:4)';
            data = testCase.synthesize(G * c);
            actual = xyzs2slep(data, testCase.Lon, testCase.Lat, 40, 3, truncation = 4);
            testCase.verifyEqual(actual, c, 'AbsTol', 2e-11);
            % Independent cap solvers can choose different signs. Compare the
            % reconstructed field from Bravo with the original samples.
            [bravo, ~, ~, ~, ~, ~, sampled] = xyz2slep(data, deg2rad(90 - testCase.Lat), ...
                deg2rad(testCase.Lon), 40, 3, 0, 0, 0, 4);
            testCase.verifyEqual(sampled.' * bravo, data, 'AbsTol', 2e-11);
            [c0, v0, n0] = xyzs2slep([2 4], [0 50], [-20 10], 60, 0);
            testCase.verifyEqual([c0 v0 n0], [3 .25 .25], 'AbsTol', 1e-14);
            cg = xyzs2slep([2 4], [0 50], [-20 10], testCase.Polygon, 0);
            testCase.verifyEqual(abs(cg), 3, 'AbsTol', 1e-14);
            testCase.verifySize(cg, [1 1]);
        end
    end

    methods (Access = private)
        function A = designMatrix(testCase, J)
            A = zeros(numel(testCase.Lon), J);

            for j = 1:J
                A(:, j) = testCase.synthesize(testCase.Basis(:, j));
            end
        end

        function [c, cov, se, source, fitted, residual] = fitUncertainty(testCase, data, J, varargin)
            [c, ~, ~, fit, design] = ...
                xyzs2slep(data, testCase.Lon, testCase.Lat, testCase.Polygon, 3, ...
                'truncation', J, 'uncertaintyOutput', 'covariance', varargin{:});
            cov = fit.coeffCov;
            se = fit.coeffStds;
            source = fit.uncSrc;
            fitted = design.A * c;
            residual = data - fitted;
        end

        function data = synthesize(testCase, coefficients)
            % Independently synthesize a grid and select irregular paired
            % locations. ULMO's plm2xyz currently rejects vector coordinates.
            grid = plm2xyz(testCase.toPlm(coefficients), 1, 'BeQuiet', true);
            data = grid(sub2ind(size(grid), 91 - testCase.Lat, testCase.Lon + 1));
        end

        function lmcosi = toPlm(~, coefficients)
            [~, ~, ~, lmcosi, ~, ~, ~, ~, ~, indices] = addmon(3);
            lmcosi(2 * size(lmcosi, 1) + indices(1:16)) = coefficients;
        end
    end
end
