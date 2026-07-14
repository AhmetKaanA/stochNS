% GO_SOLVER_MAIN Driver for stochastic unsteady Navier-Stokes simulations.
%
% This script loads the configured FEM/gPC data, prepares the shared
% time-discretization operators, runs the selected stochastic solvers, and
% saves the resulting structs to the results folder.
%
% Implemented Navier-Stokes solvers:
%   1. Monte Carlo (MC)
%   2. Stochastic Collocation (SC)
%   3. Tensor-train stochastic Galerkin (TT-SGFEM)
%
% Configure solver flags, time stepping, and tolerances in config.m.
% Data generation for the FEM and gPC expansion matrices is done separately.
%
% Ahmet Kaan Aydin (aaydin1@umbc.edu) August 2025

clear variables

%% Path setup and data loading
[fem, params, dof] = config();

%% Time grid and time operators
[fem, params, dof, sol] = setup_time_matrices(fem, params, dof);

%% Monte Carlo method
if params.runQ_MC
    [sol.usol_MC, sol.sQoI_u_MC] = solve_NS_MC(fem, params, dof);
end

%% Stochastic collocation method
if params.runQ_SC
    [sol.usol_SC, sol.sQoI_u_SC] = solve_NS_SC(fem, params, dof);
end

%% TT-SGFEM method
if params.runQ_SGtt
    [sol.usol_SGtt, sol.rel_residuals_SGtt, sol.rel_ranks_SGtt] = ...
        solve_NS_SGtt(fem, params, dof, sol.usol_det);
end

%% Save results
resultsFolder = fullfile(params.folder, 'results');
if exist(resultsFolder, 'dir') ~= 7
    mkdir(resultsFolder);
end

resultsFile = fullfile(resultsFolder, [params.dataFileName, '_results.mat']);
save(resultsFile, 'fem', 'params', 'dof', 'sol');
fprintf('Results saved to %s\n', resultsFile);
