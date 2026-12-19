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
    if params.windowsQ
        % Mean trajectory: backward Euler at the mean viscosity on the same grid.
        [Umean, Pmean] = solve_NS_det_seq(fem, params, dof, fem.A{1});
        if params.meanStartQ
            fem.Umean = Umean; fem.Pmean = Pmean;
        end
        % Windows: at most win_max_steps steps, and the fastest mean flow
        % crosses at most win_kappa elements during a window.
        tau_star = mean_flow_time_scale(fem, dof, Umean);
        sol.windows = time_windows(params.time_steps, params.win_max_steps, params.win_kappa*tau_star);
        fprintf('%d time windows (tau* = %.3g)\n', numel(sol.windows), tau_star);
        [sol.usol_SGtt, sol.window_info] = ...
            solve_NS_SGtt_windows(fem, params, dof, sol.usol_det, sol.windows);
    else
        [sol.usol_SGtt, sol.rel_residuals_SGtt, sol.rel_ranks_SGtt] = ...
            solve_NS_SGtt(fem, params, dof, sol.usol_det);
    end
end

%% Save results
resultsFolder = fullfile(params.folder, 'results');
if exist(resultsFolder, 'dir') ~= 7
    mkdir(resultsFolder);
end

resultsFile = fullfile(resultsFolder, [params.dataFileName, '_results.mat']);
save(resultsFile, 'fem', 'params', 'dof', 'sol');
fprintf('Results saved to %s\n', resultsFile);
