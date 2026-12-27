%% KERNELCP - Computes the localisation kernel for a concentration region.
%
% Syntax
%   [Kernel, XY] = ulmo.slepian.kernelcp(Lmax, region)
%   [Kernel, XY, K1, K] = ulmo.slepian.kernelcp(Lmax, region, pars, ngl, rotb)
%   Kernel = ulmo.slepian.kernelcp(__, Name=value)
%   ulmo.slepian.kernelcp(demoId)
%
% Input arguments
%   Lmax (optional) - Maximum spherical harmonic degree.
%       Default degree: 12.
%   region (optional) - Concentration region.
%       Supply a boundary-function name, {name, buffer}, a constructor
%       cell, a ulmo.GeoRegion object or a boundary outline.
%       Use 'patch' or 'sqpatch' for a parameterised patch.
%       Outline size: (nVertices, 2) for [longitude, latitude].
%       Coordinate unit: degrees.
%       Default region: 'greenland'.
%   pars (optional) - Region parameters.
%       For a name or constructor cell, specify the boundary upscaling.
%       For an outline, omit pars or supply []. The vertices identify the cache.
%       For 'patch', supply [centre colatitude, centre longitude, radius].
%       For 'sqpatch', supply [north colatitude, south colatitude,
%       west longitude, east longitude].
%       Unit: radians for patch angles.
%       Default upscaling: set by the region constructor.
%       Default 'patch' angles: deg2rad([90, 75, 30]).
%       Default 'sqpatch' angles: deg2rad([30, 90, 10, 90]).
%   ngl (optional) - Gauss-Legendre quadrature degree.
%       The calculation uses at least 2*Lmax.
%       Use 'alternative' for the serial grid method, which bypasses
%       the kernel cache.
%       Default degree: 200.
%   rotb (optional) - Whether to restore the original kernel orientation.
%       Applies to 'antarctica' and 'contshelves'.
%       Default flag: false.
%   ForceNew (name-value) - Whether to bypass the kernel cache.
%       Default flag: false.
%   SaveData (name-value) - Whether to save kernel and quadrature files.
%       Setting SaveData=false still permits cache reads.
%       Default flag: true.
%   BeQuiet (name-value) - Whether to suppress progress and cache messages.
%       Use 0.5 to report cache reads and writes only.
%       Default message level: 0.5.
%   demoId - Demonstration to run.
%       Options: 'demo1' through 'demo5'.
%
% Output arguments
%   Kernel - Localisation kernel.
%       Each degree l starts with order 0, followed by pairs (-m, m)
%       for m = 1 to l.
%       The first diagonal entry is the fractional area of the region.
%       Size: ((Lmax+1)^2, (Lmax+1)^2).
%   XY - Boundary vertices.
%       Columns give longitude and latitude, respectively.
%       Size: (nVtx, 2).
%       Unit: degrees.
%       Vertices remain in the integration orientation even when the
%       returned kernel has been rotated back to geographical coordinates.
%   K1 - Kernel after rotating the row index back to geographical position.
%   K - Rotation check obtained by applying (0, latc, -lonc) to rows of K1.
%       Request four outputs when computing the rotated kernel.
%       Each diagnostic has the size of Kernel, or is scalar zero if absent.
%
% Output files
%   KERNELC/KERNELC-<regionId>-L<Lmax>-G<N>[-rotb].nc
%       The Gauss-Legendre method reads netCDF-4 under IFILES.
%       N is the node count. Append -rotb only for rotation back.
%       Use the region ID or Outline followed by the hash of the vertices.
%       Cap<radius>X<longitude>Y<latitude> uses degrees rounded to six
%       decimal places. The calculation uses the original angles in radians.
%       SqPatch<north>_<south>_<west>_<east> uses the supplied radians.
%   sh_mode_i, sh_degree_i, sh_order_i - Indices, degrees and signed orders.
%       Axis 1 indexes MATLAB rows and axis 2 indexes columns.
%       netCDF size: (sh_mode_i), for i = 1, 2.
%   max_sh_degree - Maximum spherical harmonic degree.
%       netCDF size: scalar.
%   localisation_kernel - Returned kernel.
%   localisation_kernel_rows_rotated_back, localisation_kernel_rotation_check
%       Optional K1 and K. All three matrices use the same coordinates.
%       netCDF size: (sh_mode_2, sh_mode_1).
%   lon, lat - Boundary in the integration orientation.
%       netCDF size: (vertex).
%       Unit: degrees.
%   rotation_z, rotation_y - Optional applied angles -lonc and latc.
%       netCDF size: scalar.
%       Unit: degrees.
%   Global attributes: region_id, quadrature_degree, quadrature_node_count, rotated_back
%   and date_created.
%   gausslegendrecof.mat
%
% Examples
%   [Kernel, XY] = ulmo.slepian.kernelcp(8, 'greenland', SaveData=false);
%   angles = deg2rad([30, 90, 10, 90]);
%   K = ulmo.slepian.kernelcp(4, 'sqpatch', angles, SaveData=false);
%   ulmo.slepian.kernelcp('demo5')
%
% See also
%   ulmo.slepian.glmalpha
%
% Last modified by
%   2026/12/27, En-Chi Lee (williameclee@gmail.com)
%   2023/11/11, FJ Simons (fjsimons@alum.mit.edu)
%   2017/05/26, Alain Plattner (plattner@alumni.ethz.ch)
%   2016/09/23, Chris Harig (charig@princeton.edu)

function varargout = kernelcp(varargin)
    % Demos
    if nargin && (ischar(varargin{1}) || isStringScalar(varargin{1})) && ...
            startsWith(varargin{1}, 'demo')

        switch varargin{1}
            case 'demo1'
                kernelcp_demo1
            case 'demo2'
                kernelcp_demo2
            case 'demo3'
                kernelcp_demo3
            case 'demo4'
                kernelcp_demo4
            case 'demo5'
                kernelcp_demo5
            otherwise
                error('ULMO:kernelcp:UnknownDemo', 'Unknown demo %s.', varargin{1})
        end

        return

    end

    % Parse inputs
    [Lmax, region, pars, ngl, rotb, forceNew, saveData, beQuiet, callChain] = ...
        parseinputs(varargin);

    alternative = strcmp(ngl, 'alternative');
    rotatedBack = rotb && isa(region, 'ulmo.region.GeoRegion') && ...
        ismember(region.Name, {'antarctica', 'contshelves'});
    if ~alternative
        nGL = max(ngl, 2 * Lmax);
        nNodes = ceil((nGL + 1) / 2);
        [outputPath, regionId] = locateKernelFile(Lmax, region, pars, nNodes, rotatedBack);
        reqVars = ["sh_mode_1", "sh_degree_1", "sh_order_1", ...
            "sh_mode_2", "sh_degree_2", "sh_order_2", "max_sh_degree", ...
            "localisation_kernel", "lon", "lat"];
        if ~forceNew && ulmo.nc.hasVariables(outputPath, reqVars)
            [Klmlmp, XY, K1, K] = readKernel(outputPath, nargout);
            if beQuiet <= 1
                fprintf('[ULMO>%s] Loaded %s.\n', ...
                    callchaintext(callChain), filehref(outputPath, 'localisation kernel'));
            end
            varargout = {Klmlmp, XY, K1, K};
            return
        end
    end

    %% Computing the kernel matrix
    if beQuiet == 0
        t = tic;
        templine = 'this may take a while...';
        fprintf('[ULMO>%s] Computing localisation kernel, %s\n', ...
            callchaintext(callChain), templine);
    end

    if strcmp(region, 'patch')
        % For future reference
        th0 = pars(1);
        ph0 = pars(2);
        thR = pars(3);

        if th0 == 0
            disp('Really, should be putting in the GRUNBAUM call here')
            error('Not for polar caps! Use GRUNBAUM or SDWCAP instead')
            % BUT IN COMPARING, NOTE THAT THE SIGN MAY BE OFF
        end

        if thR > th0
            disp('Really, should be putting in the GRUNBAUM call here')
            error('Not for near-polar caps! Use GRUNBAUM, SDWCAP, then rotate')
        end

        % Convert all angles to degrees for CAPLOC only
        [lon, lat] = caploc(rad2deg([ph0 pi / 2 - th0]), rad2deg(thR), 100, 1);
        % Northern and Southern points, in radians
        thN = (th0 - thR);
        thS = (th0 + thR);
        XY = [lon, lat];
    elseif strcmp(region, 'sqpatch')
        thN = pars(1);
        thS = pars(2);
        phW = pars(3);
        phE = pars(4);
        XY = rad2deg( ...
            [phW, pi / 2 - thN; phW, pi / 2 - thS; phE, pi / 2 - thS; ...
             phE, pi / 2 - thN; phW, pi / 2 - thN]);
    else

        if isnumeric(region)
            % This case when coordinates in degrees are input as matrix
            XY = region;

        else

            try
                XY = region.Lonlat;
            catch
                XY = feval(ulmo.region.regionFuncName(region.Name), region.Upscale, region.Buffer);
            end

        end

        thN = deg2rad(90 - max(XY(:, 2)));
        thS = deg2rad(90 - min(XY(:, 2)));
    end

    % Introduce and dimensionalize variables and arrays
    [dems, ~, ~, ~, ~, mzo, bigm, bigl] = addmon(Lmax);
    dimK = (Lmax + 1) ^ 2;
    lenm = length(dems);
    Klmlmp = NaN(dimK, dimK);

    if alternative
        % Hold on and see if we can go more quickly here using GEOBOXCAP
        fax = 2 ^ 5;
        % Try oversampling the Nyquist degree by a certain factor
        degres = 180 / sqrt(Lmax * (Lmax + 1)) / fax;
        % Calculate the mask function
        [~, ~, r, lon, lat] = geoboxcap(Lmax, region, [], degres);
        % Prepare the reindexing arrays
        % We're not fully using the recursion here, so there is wastage
        % Perform the masked spherical harmonic transform
        wbar = waitbar(0, sprintf('%s: Loop over all degrees and orders', upper(mfilename)), ...
            "Name", upper(mfilename), ...
            "CreateCancelBtn", 'setappdata(gcbf,''canceling'',1)');
        cleanup = onCleanup(@() deleteWaitbar(wbar));
        % With the recursions as they are, we are not yet taking full
        % advantage of this method. See Mark Wieczorek's Fortran code which
        % presumably works better for this case.
        for l = 0:Lmax

            % Stop if cancelled by user
            if getappdata(wbar, 'canceling')
                error('ULMO:ProcessCancelledByUser', 'Kernel computation cancelled');
            end

            % Remember the normalization conventions
            theYplus = ylm(l, 0:l, deg2rad((90 - lat)), deg2rad(lon)) ...
                * 2 * sqrt(pi);
            theYmins = ylm(l, -1:-1:-l, deg2rad((90 - lat)), deg2rad(lon)) ...
                * 2 * sqrt(pi);

            for m = 0:l
                waitbar((addmup(l) + m) / addmup(Lmax), wbar);
                % Return the expansion coefficients in "standard" real
                % harmonics order
                lmcosiplus = xyz2plm((-1) ^ m * theYplus(:, :, m + 1) .* r, Lmax);
                % Reindex the coefficients to "standard" localization kernel order
                % and put them into where the positive m sits
                posm = addmoff(l - 1) + 2 * m + 1;
                % Redundant check that we are at the right order and degree
                % difer(bigl(posm)-l)
                % difer(bigm(posm)-m)
                Klmlmp(posm, :) = lmcosiplus(2 * size(lmcosiplus, 1) + mzo)';

                if m > 0
                    % Return the expansion coefficients in "standard" real
                    % harmonics order
                    lmcosimins = xyz2plm((-1) ^ m * theYmins(:, :, m) .* r, Lmax);
                    % Also do the negatives which come right before the positives
                    Klmlmp(posm - 1, :) = lmcosimins(2 * size(lmcosimins, 1) + mzo)';
                end

            end

        end

        % NOTE : THIS PIECE OF THE CODE IS REPEATED VERBATIM BELOW
        % By whichever way you obtained the kernel, now check if you might want
        % to rotate it back so its eigenvectors are "right", right away,
        % e.g. for Antarctica or ContShelves without needing to rotate as
        % part of LOCALIZATION
        if rotb
            disp(' ')
            disp('The input coordinates were rotated. Kernel will be unrotated,')
            disp('so its eigenfunctions will show up in the right place')
            disp(' ')
            % Get the rotation parameters for this particular region
            if isa(region, 'ulmo.region.GeoRegion')
                [XY, lonc, latc] = region.Lonlat;
            else
                [XY, lonc, latc] = feval(ulmo.region.regionFuncName(region), pars);
            end

            if nargout < 4
                % Rotate the kernel, properly
                [Klmlmp, ~] = klmlmp2rot(Klmlmp, lonc, latc);
            else
                % Some extra verification in here
                [Klmlmp, ~, ~] = klmlmp2rot(Klmlmp, lonc, latc);
            end

            % else
            %     [lonc, latc, K1, K] = deal(0);
        end

    else
        % Regular Gauss-Legendre method here (not alternative)

        % Calculating different Gauss-Legendre points for all possible product
        % degrees is not a good idea since they get multiplied by more
        % functions of theta
        intv = cos([thS thN]);
        % These are going to be the required colatitudes - forget XY
        [w, x, N] = gausslegendrecof(nGL, [], intv);

        if saveData
            save(fullfile(getenv('IFILES'), 'gausslegendrecof.mat'), 'w', 'x', 'N')
        end

        % fprintf('%s calculated %i Gauss-Legendre points and weights\n', upper(mfilename), N)

        % First calculate the Legendre functions themselves
        % Note that dimK==sum(dubs)
        % dubs = repmat(2, lenm, 1);
        % dubs(mz) = 1;
        % comdi = [];
        % First, calculate all the Legendre functions themselves
        Xlm = NaN(length(x), lenm);

        % Calculate the Legendre polynomials
        ind = 0;

        for l = 0:Lmax
            Xlm(:, ind + 1:ind + l + 1) = ...
                (legendre(l, x(:)', 'sch') * sqrt(2 * l + 1))';
            ind = ind + l + 1;
        end

        if strcmp(region, 'patch')
            % Longitude intervals for the spherical patch
            phint = dphpatch(acos(x), thR, th0, ph0);
        elseif strcmp(region, 'sqpatch')
            % Always the same longitudinal integration interval
            phint = repmat([phW, phE], length(x), 1);
        else
            % Now we may have multiple pairs
            phint = dphregion(acosd(x), [], XY);
            phint = deg2rad(phint);
        end

        % The number of elements that will be calculated is
        % nel = (dimK ^ 2 + dimK) / 2;

        parfor lm1dex = 1:dimK
            l1 = bigl(lm1dex);
            m1 = bigm(lm1dex);
            % Can only use the loop variable once per index.  So for Klmlmp,
            % also use index=lm1dex
            index = lm1dex;
            ondex = 0;
            I = NaN([length(x), dimK - index + 1]);
            % Instead of counting up andex and undex, write expressions for
            % them analytically for the row of Klmlmp we are calculating
            % countdown = [dimK:-1:1];
            % andex = 1 + sum(countdown(1:(index - 1)));
            % undex = sum(countdown(1:index));
            % We know bigo, andex, and undex, so just calculated exactly which
            % parts of XlmXlmp you need for this specific iteration
            smalll1 = abs(l1);
            smallm1 = abs(m1);
            pos1 = 1/2 * (smalll1) ^ 2 +1/2 * smalll1 + smallm1 + 1;
            XlmXlmp = 0;

            for lm2dex = lm1dex:dimK
                l2 = bigl(lm2dex);
                m2 = bigm(lm2dex);
                smalll2 = abs(l2);
                smallm2 = abs(m2);
                pos2 = 1/2 * (smalll2) ^ 2 +1/2 * smalll2 + smallm2 + 1;
                ondex = ondex + 1;
                XlmXlmp(1:length(x), ondex) = Xlm(:, pos1) .* Xlm(:, pos2);
                % Now evaluate the longitudinal integrals at the GL points
                if m1 > 0 && m2 > 0
                    I(:, ondex) = sinsin(acos(x), m1, m2, phint);
                elseif m1 <= 0 && m2 <= 0
                    I(:, ondex) = coscos(acos(x), m1, m2, phint);
                elseif m1 > 0 && m2 <= 0 % Got rid of redundant, pars below here
                    I(:, ondex) = sincos(acos(x), m1, m2, phint);
                elseif m1 <= 0 && m2 > 0
                    I(:, ondex) = sincos(acos(x), m2, m1, phint);
                end

            end

            % Do the calculation and set as a temp variable
            temprow = (w(:)' * (XlmXlmp .* I));
            % Pad the temp variable with the appropriate zeros out front
            temprow = [zeros(1, (index - 1)) temprow];
            % Now we can distribute over the kernel.  We need to do it this way
            % because if you slice Klmlmp with the loop variable (lm1dex) then
            % all other indicies need to be constant, or ':', or 'end.'
            Klmlmp(lm1dex, :) = temprow;
        end %parfor

        % Symmetrize the Kernel
        Klmlmp = Klmlmp + Klmlmp' - eye(size(Klmlmp)) .* Klmlmp;

        % Verify that the first value correctly gives the area of
        % the patch
        if strcmp(region, 'patch')
            parea = 2 * pi * (1 - cos(thR));
            apo = abs(parea - Klmlmp(1)) / parea;
            % fprintf( ...
            %     'Area of the patch approximated to within %5.2f %s\n', ...
            %     apo * 100, '%')

            if apo * 100 > 1
                error('Something wrong with the area element: radians/degrees ?')
            end

        elseif strcmp(region, 'sqpatch')
            parea = (cos(thN) - cos(thS)) * (phE - phW);
            apo = abs(parea - Klmlmp(1)) / parea;
            % fprintf( ...
            %     'Area of the patch approximated to within %5.2f %s\n', ...
            %     apo * 100, '%')

            if apo * 100 > 1
                error('Something wrong with the area element: radians/degrees ?')
            end

        else
            % fprintf('Area of the region approximated as %8.3e\n', ...
            %     Klmlmp(1))
        end

        % To make this exactly equivalent to Tony's \ylm, i.e. undo what we
        % did above here, taking the output of YLM and multiplying
        Klmlmp = Klmlmp / (4 * pi);

        % This then makes Klmlmp(1) the fractional area on the sphere
    end

    if beQuiet == 0
        fprintf(repmat('\b', 1, length(templine) + 1));
        fprintf('took %.1f seconds.\n', toc(t));
    end

    % NOTE : THIS PIECE OF THE CODE IS REPEATED VERBATIM ABOVE
    % By whichever way you obtained the kernel, now check if you might want
    % to rotate it back so its eigenvectors are "right", right away,
    % e.g. for Antarctica or ContShelves without needing to rotate as
    % part of LOCALIZATION
    if rotatedBack
        [XY, lonc, latc] = feval(ulmo.region.regionFuncName(region.Name), ...
            "Upscale", region.Upscale, "Buffer", region.Buffer);

        if nargout < 4
            % Rotate the kernel, properly
            [Klmlmp, K1] = klmlmp2rot(Klmlmp, lonc, latc);
            K = 0;
        else
            % Some extra verification in here
            [Klmlmp, K1, K] = klmlmp2rot(Klmlmp, lonc, latc);
        end

    else
        [lonc, latc, K1, K] = deal(0);
    end

    %% Saving and returning variables
    varargout = {Klmlmp, XY, K1, K};

    if alternative || ~saveData
        return
    end

    writeKernel(outputPath, regionId, nGL, N, bigl, bigm, XY, Klmlmp, ...
        rotatedBack, -lonc, latc, K1, K, nargout >= 4);

    if beQuiet <= 1
        fprintf('[ULMO>%s] Saved %s.\n', ...
            callchaintext(callChain), filehref(outputPath, 'localisation kernel'));
    end

end

%% Subfunctions
function varargout = parseinputs(Inputs)
    % Define fallback values
    dfOpt.Lmax = 12;
    dfOpt.region = 'greenland';
    dfOpt.pars = [];
    dfOpt.ngl = 200;
    dfOpt.rotb = false;
    dfOpt.ForceNew = false;
    dfOpt.SaveData = true;
    dfOpt.BeQuiet = 0.5;

    ip = inputParser;
    addOptional(ip, 'Lmax', dfOpt.Lmax, ...
        @(x) isnumeric(x) || isempty(x));
    addOptional(ip, 'region', dfOpt.region, ...
        @(x) isnumeric(x) || iscell(x) || isa(x, 'ulmo.region.GeoRegion') || isempty(x) || ...
        ((ischar(x) || isStringScalar(x)) && ~any(strcmpi(x, ip.Parameters))));
    addOptional(ip, 'pars', dfOpt.pars, ...
        @(x) isnumeric(x) || iscell(x) || isempty(x) || ...
        ((ischar(x) || isStringScalar(x)) && ~any(strcmpi(x, ip.Parameters))));
    addOptional(ip, 'ngl', dfOpt.ngl, ...
        @(x) isnumeric(x) || strcmp(x, 'alternative') || isempty(x));
    addOptional(ip, 'rotb', dfOpt.rotb, ...
        @(x) isnumeric(x) || islogical(x) || isempty(x));
    addParameter(ip, 'ForceNew', dfOpt.ForceNew, ...
        @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'SaveData', dfOpt.SaveData, ...
        @(x) islogical(x) || isnumeric(x));
    addParameter(ip, 'BeQuiet', dfOpt.BeQuiet, ...
        @(x) (isnumeric(x) || islogical(x)) && isscalar(x));
    addParameter(ip, 'CallChain', {}, @iscell);
    parse(ip, Inputs{:});

    Lmax = conddefval(ip.Results.Lmax, dfOpt.Lmax);
    region = conddefval(ip.Results.region, dfOpt.region);
    pars = conddefval(ip.Results.pars, dfOpt.pars);
    ngl = conddefval(ip.Results.ngl, dfOpt.ngl);
    rotb = logical(conddefval(ip.Results.rotb, dfOpt.rotb));
    forceNew = logical(ip.Results.ForceNew);
    saveData = logical(ip.Results.SaveData);
    beQuiet = uint8(double(ip.Results.BeQuiet) * 2);
    callChain = [ip.Results.CallChain, {['ulmo.slepian.', mfilename]}];

    if (ischar(region) || isStringScalar(region)) && strcmp(region, 'patch')
        pars = conddefval(pars, deg2rad([90, 75, 30]));
    elseif (ischar(region) || isStringScalar(region)) && strcmp(region, 'sqpatch')
        pars = conddefval(pars, deg2rad([30, 90, 10, 90]));
    else
        ulmo.region.mustBeRegionSpec(region, AcceptLonLat=true, AcceptConstructorCell=true);
        assert(~isnumeric(region) || ~(ischar(pars) || isStringScalar(pars)), ...
            'ULMO:kernelcp:OutlineLabel', 'Omit the outline label. The vertices identify the cache.');
        region = ulmo.region.resolveRegionSpec(region, DefaultUpscale=pars);
    end

    varargout = ...
        {Lmax, region, pars, ngl, rotb, forceNew, saveData, beQuiet, callChain};
end

function [path, regionId] = locateKernelFile(Lmax, region, pars, nNodes, rotatedBack)
if isnumeric(region)
    regionId = "Outline" + hash(region, 'sha1');
elseif isa(region, 'ulmo.region.GeoRegion')
    regionId = string(region.Id);
elseif strcmp(region, 'sqpatch')
    angles = arrayfun(@num2filename, pars(:), UniformOutput = false);
    regionId = "SqPatch" + strjoin(angles, '_');
else
    angles = rad2deg(pars);
    angles(1) = 90 - angles(1);
    angles = round(angles, 6);
    regionId = "Cap" + num2filename(angles(3)) + "X" + num2filename(angles(2)) + ...
        "Y" + num2filename(angles(1));
end

name = "KERNELC-" + regionId + "-L" + Lmax + "-G" + nNodes;
if rotatedBack
    name = name + "-rotb";
end

path = fullfile(getenv('IFILES'), "KERNELC", name + ".nc");
end

function [kernel, XY, K1, K] = readKernel(path, nOutputs)
kernel = ncread(path, 'localisation_kernel');
XY = [];
K1 = 0;
K = 0;
if nOutputs >= 2
    XY = [ncread(path, 'lon'), ncread(path, 'lat')];
end
if nOutputs >= 3 && ulmo.nc.hasVariables(path, "localisation_kernel_rows_rotated_back")
    K1 = ncread(path, 'localisation_kernel_rows_rotated_back');
end
if nOutputs >= 4 && ulmo.nc.hasVariables(path, "localisation_kernel_rotation_check")
    K = ncread(path, 'localisation_kernel_rotation_check');
end
end

function writeKernel(path, regionId, nGL, nNodes, degrees, orders, XY, kernel, ...
        rotatedBack, rotationZ, rotationY, K1, K, checked)
folder = fileparts(path);
if ~isfolder(folder), mkdir(folder); end
tmp = string(tempname(folder)) + ".nc";
cleanup = onCleanup(@() deletefileifpresent(tmp));

ulmo.nc.writeShCoordinate(tmp, degrees, orders, Alias = 1);
ulmo.nc.writeShCoordinate(tmp, degrees, orders, Alias = 2);
ulmo.nc.writeVariable(tmp, 'lon', XY(:, 1), Dimensions = {'vertex'}, ...
    Attributes = {'long_name', 'boundary longitude in integration orientation', 'units', 'degrees_east'});
ulmo.nc.writeVariable(tmp, 'lat', XY(:, 2), Dimensions = {'vertex'}, ...
    Attributes = {'long_name', 'boundary latitude in integration orientation', 'units', 'degrees_north'});
writeKernelMatrix(tmp, 'localisation_kernel', kernel, 'localisation kernel');

if rotatedBack
    % Track which rotations ran
    writeKernelMatrix(tmp, 'localisation_kernel_rows_rotated_back', K1, ...
        'localisation kernel with row index rotated back to geographical position');
    if checked
        writeKernelMatrix(tmp, 'localisation_kernel_rotation_check', K, ...
            'rotation check after applying (0, latc, -lonc) to rows of the intermediate kernel');
    end
    comment = ['Active rotation from integration to geographical position following plm2rot. ', ...
        'First rotate about fixed z (positive from +y towards +x), ', ...
        'then about fixed y (positive from +x towards +z).'];
    ulmo.nc.writeVariable(tmp, 'rotation_z', double(rotationZ), ...
        Attributes = {'long_name', 'rotation back about fixed z', 'units', 'degrees', 'comment', comment});
    ulmo.nc.writeVariable(tmp, 'rotation_y', double(rotationY), ...
        Attributes = {'long_name', 'rotation back about fixed y', 'units', 'degrees', 'comment', comment});
end

ncwriteatt(tmp, '/', 'region_id', char(regionId));
ncwriteatt(tmp, '/', 'quadrature_degree', nGL);
ncwriteatt(tmp, '/', 'quadrature_node_count', int32(nNodes));
ncwriteatt(tmp, '/', 'rotated_back', uint8(rotatedBack));
ulmo.nc.writeCreationTime(tmp);

assert(~isfolder(path), 'ULMO:kernelcp:InvalidDestination', ...
    'Cannot replace the directory %s with a kernel file.', path);
movefile(tmp, path, 'f');
end

function writeKernelMatrix(path, name, values, longName)
ulmo.nc.writeVariable(path, name, values, Dimensions = {'sh_mode_1', 'sh_mode_2'}, ...
    Attributes = {'long_name', longName, 'coordinates', 'sh_degree_1 sh_order_1 sh_degree_2 sh_order_2'});
end
