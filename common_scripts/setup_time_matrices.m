function [fem, params, dof, sol] = setup_time_matrices(fem, params, dof)
% SETUP_TIME_MATRICES Computes the time steps and time matrices needed for the solver
% Interpolates the deterministic problem solutions to set up the initial guess of the stochastic problem
%
% Inputs:
%   fem       Struct containing FEM and gPC expansion data.
%   params    Struct containing solver and time-stepping parameters.
%   dof       Struct containing degree-of-freedom information.
%
% Outputs:
%   fem       Updated with time operators.
%   params    Updated with time-step metadata.
%   dof       Updated with the number of time steps.
%   sol       Deterministic initialization data, if requested.
%
% Ahmet Kaan Aydin (aaydin1@umbc.edu) August 2025

sol = struct();

if params.sequential_initQ
    % Use sequential solution to deterministic problem for initial
    % guess and timesteps
    [sol.usol_det_base, params.time_steps_det, sol.usol_det, params.time_steps] = solve_NS_det(fem, params, dof);
    dof.nt = length(params.time_steps);              % Number of time steps
else
    % uniform time-steps
    params.time_steps = params.dt * ones(1, dof.nt);
    sol.usol_det = [];
end

% Resolve the requested QoI rows only after dof.nt is known. An empty time
% selection means the final time step, which is the visualization default.
if isempty(params.qoi_time_steps)
    params.qoi_time_steps = dof.nt;
end
if any(params.qoi_time_steps < 1 | params.qoi_time_steps > dof.nt | ...
        params.qoi_time_steps ~= floor(params.qoi_time_steps))
    error('qoi_time_steps must contain integers in 1:dof.nt.');
end
if any(params.qoi_location_dofs < 1 | params.qoi_location_dofs > dof.nv | ...
        params.qoi_location_dofs ~= floor(params.qoi_location_dofs))
    error('qoi_location_dofs must contain integers in 1:dof.nv.');
end
[qoiTimeGrid, qoiDofGrid] = ndgrid( ...
    params.qoi_time_steps, params.qoi_location_dofs);
params.QoI_dofs = (qoiTimeGrid(:) - 1)*dof.nv + qoiDofGrid(:);

%% Monolithic System %%
% Setup time related matrices for the monolithic system
fem.t_mat = diag(-1./params.time_steps(2:end), -1) + diag(1./params.time_steps);   % Time matrix : T
fem.t_id = speye(dof.nt);                                                          % Identity matrix of size nt : I_{nt}
fem.t_bndVec = ones(dof.nt,1) - exp(-10*cumsum(params.time_steps))';                % Time matrix for boundary T_\partial

% Create the inverse of the time matrix
fem.lower_t_mat = tril(ones(dof.nt, dof.nt)); % Lower triangular part of the time matrix
fem.diag_t_mat = diag(params.time_steps);     % Diagonal part of the time matrix
fem.t_mat_inv = fem.lower_t_mat * fem.diag_t_mat;

params.avg_timestep = mean(params.time_steps);
end
