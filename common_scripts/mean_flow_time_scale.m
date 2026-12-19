function [tau_star, h, Umax] = mean_flow_time_scale(fem, dof, Umean)
% mean_flow_time_scale Time the fastest mean flow needs to cross one element.
%
% tau_star = h/U_max, with h the smallest element width and U_max the
% largest nodal speed of the mean flow at the last time level.
%
% Inputs:
%   fem, dof   FEM data (fem.xy, fem.interior, fem.bound_xy, fem.bc)
%   Umean      interior mean velocity, nv-by-nt (from solve_NS_det_seq)
%
% by Ahmet Aydin, 2026.

ub = zeros(dof.nv_b, 1);
ub(fem.interior) = Umean(:, end);
ub(fem.bound_xy) = fem.bc;
h = 2*min(diff(unique(fem.xy(:,1))));          % Q2 elements: two node spacings
Umax = max(hypot(ub(1:dof.nvtx), ub(dof.nvtx+1:end)));
tau_star = h/Umax;
end
