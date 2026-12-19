function windows = time_windows(time_steps, max_steps, max_length)
% time_windows Split a step sequence into consecutive time windows.
%
% A window is closed when it has max_steps steps, or when the next step
% would make its length (sum of its steps) exceed max_length. A step longer
% than max_length forms a window of its own.
%
% With max_length = kappa*tau_star, where tau_star = h/U_max is the time the
% fastest mean flow needs to cross one element (mean_flow_time_scale), the
% fastest mean flow crosses at most kappa elements during a window. The
% defaults of config.m are max_steps = 10 and kappa = 4.
%
% Inputs:
%   time_steps  step sizes of the whole grid
%   max_steps   largest number of steps in a window
%   max_length  largest length of a window in time (Inf: no limit)
%
% Output:
%   windows     cell array of index vectors, a partition of 1:numel(time_steps)
%
% by Ahmet Aydin, 2026.

if nargin < 3, max_length = Inf; end
time_steps = time_steps(:)';
n = numel(time_steps);
windows = {};
s = 1;
while s <= n
    e = s; len = time_steps(s);
    while e < n && (e - s + 1) < max_steps && len + time_steps(e+1) <= max_length
        e = e + 1; len = len + time_steps(e);
    end
    windows{end+1} = s:e; %#ok<AGROW>
    s = e + 1;
end
end
