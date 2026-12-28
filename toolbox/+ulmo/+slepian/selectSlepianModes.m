%% ulmo.slepian.selectSlepianModes - Selects basis column indices by concentration or input order.
%
% Syntax
%   idxs = ulmo.slepian.selectSlepianModes(V, J)
%   idxs = ulmo.slepian.selectSlepianModes(V, J, SortByConcentration=false)
%
% Input arguments
%   V - Concentration eigenvalues in basis column order.
%   J - Resolved number of modes to retain.
%   SortByConcentration (name-value) - Whether to rank modes by decreasing
%       concentration. Equal values retain their input order.
%       Default flag: true.
%
% Output arguments
%   idxs - Column indices in the requested order.
%       Size: (1, J).
%
% See also
%   ulmo.slepian.resolveSlepianModeCount
%
% Created by
%   2026/12/28, En-Chi Lee (williameclee@gmail.com)

function idxs = selectSlepianModes(V, J, options)
arguments (Input)
    V (:, 1) {mustBeNumeric, mustBeReal, mustBeFinite}
    J (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive}
    options.SortByConcentration (1, 1) logical = true
end

arguments (Output)
    idxs (1, :) double
end

assert(J <= numel(V), 'ULMO:selectSlepianModes:TooManyModes', ...
    'Requested %d modes, but only %d are available.', J, numel(V));
if ~options.SortByConcentration || issorted(V, 'descend')
    idxs = 1:J;
else
    [~, order] = sort(V, 'descend');
    idxs = order(1:J).';
end
end
