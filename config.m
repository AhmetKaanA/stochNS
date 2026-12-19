function [fem, params, dof] = config()
% config Set solver options and load or generate FEM data.
%
% Set new_dataQ below to regenerate the FEM/gPC data. Otherwise, the
% configured data file is loaded. Edit specific_flow.m for other boundaries.

params = struct();  % Initialize the parameters struct
dof = struct();     % Initialize the degrees of freedom struct

%% Main solver options
params.new_dataQ = 1;           % 1: generate FEM data, 0: load the existing data file (make sure to change file name)
params.runQ_MC = 1;             % 1: run Monte Carlo, 0: skip Monte Carlo
params.MC = 10;                 % Monte Carlo sample count
params.runQ_SC = 1;             % 1: run stochastic collocation, 0: skip stochastic collocation
params.runQ_SGtt = 1;           % 1: run stochastic Galerkin in TT format, 0: skip stochastic Galerkin in TT format
params.sequential_initQ = 1;    % 1: sequential initialization of timesteps, 0: no sequential solver (setup time step size and number of steps)
params.windowsQ = 1;            % 1: solve TT-SGFEM on consecutive time windows, 0: one all-at-once system for the whole interval
params.win_max_steps = 10;      % largest number of time steps in a window
params.win_kappa = 4;           % window length at most win_kappa*tau_star, tau_star = h/U_max of the mean flow
params.meanStartQ = 1;          % 1: start each window from the mean trajectory (backward Euler at the mean viscosity), 0: from the previous state

%% path setup
params.folder = fileparts(which(mfilename));
addpath(genpath(params.folder));

cd(fullfile(params.folder, 'external_toolboxes', 'TT-Toolbox-2.3'))
setup
cd(params.folder)


%% load or generate FEM data
if params.new_dataQ
   % Physical and discretization parameters passed to go_sfem.
   params.U = 1;                    % maximum inflow velocity
   params.L = 2;                    % channel width
   params.Re = 200;                 % Reynolds number
   params.b_out = 8.0000;           % channel length
   params.viscosity = (params.U*params.L)/params.Re;
   params.nc = 4;                   % grid level: 3, 4, 5, or 6
   params.grid_type = 1;            % 1: uniform, 2: stretched grid
   params.q_in = 3;                 % element type; 3 is Q2-Q1
   params.domain_type = 'NarrowChannel';
   params.enclosed = 0;             % 0: open flow, 1: enclosed flow

   % Stochastic field parameters.
   params.distribution = 'lognormal';
   params.KL = 2;                   % stochastic dimension
   params.P = 3;                    % solution gPC order
   params.CoV = 0.100;              % coefficient of variation
   params.relCorrLx = 1/4;          % relative x correlation length
   params.relCorrLy = 1/4;          % relative y correlation length
   params.normalize_cijk = 1;  % 0: orthogonal, 1: orthonormal gPC basis

   fem = go_sfem(params);
   params.dataFileName = fem.name;
else
   % This file must already exist in mdata when new_dataQ is zero.
   params.dataFileName = 'sfemNarrowChannelnc4_b8_Re100_lognormal_KL2PK6P3_CoV10';
   cd(fullfile(params.folder, 'mdata'))
   load([params.dataFileName, '.mat'], 'fem')
   cd(params.folder)
end

params.MC_checkpointFile = fullfile(params.folder, 'results', [params.dataFileName, '_MC_checkpoint.mat']);

if params.sequential_initQ
    %% sequential time grid and initial guess
    params.dtzero = 1e-3;               % initial deterministic time step
    params.time_dep = 'transient';
    params.tfinal = .2;                % final time
    params.tol_det = 1e-3;             % deterministic tolerance
    params.nstar = 10;                 % averaging frequency
else
    %% uniform time grid with zero initial guess
    dof.nt = 2^4;                      % number of time steps
    params.dt = 2^-6;                  % time-step size
end
params.max_timesteps = 300;          % maximum deterministic time steps
params.rmax = 10;                    % maximum TT rank for convection


% Iteration limits.
params.maxit_MC = 10;
params.maxit_MC_picard = 30;
params.maxit_SG_picard = 5;
params.maxit_SGtt_picard = 10;
params.maxit_gmres_SGtt = 50;
params.maxit_gmres_SGtt_inner = 50;

% Preconditioner choices.
params.precon_type_MC = 1;          % 1: no preconditioning, 2: precon testing case
params.precon_type_SC = 1;          % 1: no preconditioning, 2: precon testing case
params.precon_type_SGtt = 3;        % 1: no preconditioning, 3/4: LSC-based preconditioning
% Inner GMRES Preconditioners:
% 1: No preconditioning
% 2: Mean Simple Preconditioner (T x I x M)
% 3: (E x I x (tau*M + A_0))
% 4: (E x I x (tau*M + A_0 + N_0))
% 5: Neumann series preconditioner
% 6: CP rank-1 preconditioner
params.precon_type_SGtt_inner = 6;   % 6 (CP1) is the preconditioner of the windowed solver

params.innerGmresQ = 1;  % 0: rank-one approximation, 1: inner GMRES
params.refineQ = 0;      % 1: refine time steps, 0: keep the original grid

% Solver tolerances.
params.tol_MC = 1e-2;
params.tol_MC_picard = 1e-3;
params.tol_SGtt_picard = 1e-2;
params.tol_gmres_SGtt = 1e-1;
params.tol_gmres_SGtt_inner = 5e-1;
params.tol_round_inner = 1e-3;
params.tol_round_outer = 5e-4;
params.tol_round_gmres = 5e-5;
params.tol_round_conv_cheap = 1e-1;

% Solver switches.
params.relative_roundQ = 1;
params.InitMeanUzeroQ = 0;
params.MC_maxRuntimeSec = 3000;
params.MC_resumeFromCheckpoint = false;

%% degrees of freedom and postprocessing
dof.nv_b = size(fem.A{1},1);    % velocity dofs including boundary nodes
dof.nvtx = dof.nv_b/2;          % velocity nodes per component
dof.np = fem.np;                % pressure dofs
dof.nbnd = length(fem.bound);   % boundary nodes per component
dof.nv = dof.nv_b-2*dof.nbnd;   % interior velocity dofs
dof.d = fem.NP;                 % number of gPC basis functions
dof.ne = length(fem.A);         % stochastic expansion terms

params.acc = fem.P+1;           % quadrature accuracy
params.expand_factor = 1;       % refinement factor

% Velocity QoIs are indexed inside the monolithic solution as
% row = (time_step - 1)*dof.nv + local_velocity_dof.
% Leave qoi_time_steps empty to select the final step after the time grid
% has been constructed in setup_time_matrices.
params.qoi_time_steps = [];
params.qoi_location_dofs = 238;      % horizontal velocity at (2.5, 0)
fem.bound_xy = [fem.bound; fem.bound + dof.nvtx];
fem.interior = setdiff(1:dof.nv_b, fem.bound_xy)';
[bcx,bcy] = specific_flow(fem.xy(fem.bound,1),fem.xy(fem.bound,2));
fem.bc = [bcx;bcy];
fem.gPC_id = speye(dof.d);
fem.gPC_bndVec = zeros(dof.d,1);
fem.gPC_bndVec(1) = 1;

% Load the random samples used by the Monte Carlo solver.
cd(fullfile(params.folder, 'common_scripts'))
load('sXi_randn.mat', 'sXi')
cd(params.folder)
params.sXi = sXi(1:fem.KL,1:params.MC);

end
