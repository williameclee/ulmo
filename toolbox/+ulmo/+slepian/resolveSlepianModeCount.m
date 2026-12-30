%% ulmo.slepian.resolveSlepianModeCount - Resolves the number of modes to retain.
%
% Syntax
%   J = ulmo.slepian.resolveSlepianModeCount(request, available)
%   J = ulmo.slepian.resolveSlepianModeCount(request, available, shannonNum)
%   [J, idxs] = ulmo.slepian.resolveSlepianModeCount("Shannon+ties", available, shannonNum, Eigenvalues=V)
%   J = ulmo.slepian.resolveSlepianModeCount(__, SuppliedBasis=true)
%
% Input arguments
%   request - Positive integer, "all", "Shannon" or "Shannon+ties".
%       Text is case-insensitive.
%   available - Number of columns in the basis before selection.
%   shannonNum (optional) - Shannon number of the full basis.
%       Both Shannon selections round to the nearest integer and retain
%       at least one mode, up to the available count.
%   Eigenvalues (name-value) - Concentration eigenvalues in basis order.
%       Required for "Shannon+ties", which includes every available mode
%       with exactly the same concentration as the last retained mode.
%       Size: one entry per available mode.
%   SuppliedBasis (name-value) - Whether the caller supplied the basis.
%       If a numeric or rounded Shannon count exceeds the supplied width,
%       warn and retain all supplied columns. For a computed basis, an
%       excessive numeric count raises an error.
%       Default flag: false.
%
% Output arguments
%   J - Number of retained modes.
%   idxs - Selected column indices, ranked by decreasing concentration
%       when Eigenvalues is supplied. Supplied bases keep their input order.
%       Size: (1, J).
%
% See also
%   ulmo.slepian.selectSlepianModes
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/30, En-Chi Lee (williameclee@gmail.com)

function [J, idxs] = resolveSlepianModeCount(request, available, shannonNum, options)
arguments (Input)
    request {ulmo.slepian.mustBeTruncation}
    available (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive}
    shannonNum {mustBeNumeric, mustBeScalarOrEmpty, mustBeReal, mustBeFinite, mustBeNonnegative} = []
    options.Eigenvalues (:, 1) {mustBeNumeric, mustBeReal, mustBeFinite} = zeros(0, 1)
    options.SuppliedBasis (1, 1) logical = false
end

includeTies = strcmpi(request, "Shannon+ties");
if strcmpi(request, "all")
    J = available;
elseif includeTies || strcmpi(request, "Shannon")
    assert(~isempty(shannonNum), 'ULMO:resolveSlepianModeCount:MissingShannonNumber', ...
        'Supply the full Shannon number for a Shannon selection.');
    J = max(1, round(double(shannonNum)));
else
    J = double(request);
    assert(options.SuppliedBasis || J <= available, ...
        'ULMO:resolveSlepianModeCount:TooManyModes', ...
        'Requested %d modes, but only %d are available.', J, available);
end

if options.SuppliedBasis && J > available
    warning('ULMO:resolveSlepianModeCount:InsufficientModes', ...
        'Requested %d modes. Retaining all %d supplied modes.', J, available);
end
J = min(J, available);

V = options.Eigenvalues;
if includeTies || ~isempty(V)
    assert(numel(V) == available, 'ULMO:resolveSlepianModeCount:Eigenvalues', ...
        'Supply one concentration eigenvalue per available mode.');
end
if includeTies
    % Rank before extending the cutoff because polar files group signed orders.
    order = ulmo.slepian.selectSlepianModes(V, available);
    J = find(V(order) == V(order(J)), 1, 'last');
    idxs = order(1:J);
    if options.SuppliedBasis, idxs = sort(idxs); end
elseif nargout > 1
    if options.SuppliedBasis || isempty(V)
        idxs = 1:J;
    else
        idxs = ulmo.slepian.selectSlepianModes(V, J);
    end
end
end
