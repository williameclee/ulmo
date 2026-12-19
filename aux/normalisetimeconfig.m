%% NORMALISETIMECONFIG - Normalises a time step and generates its temporal cache key.
%
% Syntax
%   [tstep, mthd, useMean, config] = NORMALISETIMECONFIG(tstep, mthd)
%
% Input arguments
%   tstep - Native sampling ([] or ""), a positive scalar number of days or
%       duration, or one of the names 'midmonth' and 'GRACE'.
%   mthd - Interpolation method or 'mean' for fixed-step averaging.
%
% Output arguments
%   tstep - Normalised time step.
%       Empty inputs become [].
%       Numeric days become a duration and named steps become lower-case scalar strings.
%   mthd - Lower-case method as a scalar string.
%   useMean - Whether to average over named epochs or fixed-step windows.
%   config - Temporal cache key as a character vector.
%       Native sampling gives 'Tnative'. Named epochs give 'Tmidmonth'
%       or 'Tgrace'. Fixed steps use 'T<seconds>s_<method>', with
%       seconds formatted by num2filename.
%
% See also
%   processfieldtime, mustBeTimeStep, num2filename
%
% Created by
%   2026/11/08, En-Chi Lee (williameclee@gmail.com)
%
% Last modified
%   2026/12/17, En-Chi Lee (williameclee@gmail.com)

function [tstep, mthd, useMean, config] = normalisetimeconfig(tstep, mthd)

arguments (Input)
    tstep {mustBeTimeStep}
    mthd (1, 1) string
end

mthd = lower(mthd);

if isempty(tstep) || isequal(tstep, "")
    tstep = [];
elseif isnumeric(tstep)
    tstep = days(tstep);
elseif ischar(tstep) || isstring(tstep)
    tstep = lower(string(tstep));
end

% Both named time steps use epoch averages
useMean = ~isempty(tstep) && (isstring(tstep) || mthd == "mean");

if isempty(tstep)
    config = 'Tnative';
elseif isduration(tstep)
    config = sprintf('T%ss_%s', num2filename(seconds(tstep)), mthd);
else
    config = sprintf('T%s', tstep);
end
end
