function [usol_MC, sQoI_u_MC] = solve_NS_MC(fem, params, dof)
% solve_NS_MC Monte Carlo solver for the stochastic Navier-Stokes problem.
%
% Draws parameter samples, solves one deterministic Navier-Stokes problem per
% sample, and accumulates the stochastic coefficient solution and QoIs.
% Completed samples are checkpointed so a time-limited run can be resumed.
%
% Inputs:
%   fem       FEM and stochastic Galerkin data, including gPC information
%   params    Monte Carlo settings, QoI indices, and checkpoint options
%   dof       degree-of-freedom data
%
% Outputs:
%   usol_MC       accumulated stochastic solution averaged over completed samples
%   sQoI_u_MC     QoI values for each Monte Carlo sample
%
% sample files are sXi_randn.mat or sXi_rand.mat.
%
% by Ahmet Aydin, 2025.

% Initialize the sampling state and solution accumulators.
params.SampleMethod = 'MC';
tstart = tic;
usol_MC_sum = zeros(dof.nt*(dof.nv+dof.np), dof.d);
sQoI_u_MC = NaN(length(params.QoI_dofs), params.MC);
params.sample_no = 0;
completed_samples = 0;

% Create the checkpoint directory when a path is supplied.
checkpointFolder = fileparts(params.MC_checkpointFile);
if ~isempty(checkpointFolder) && exist(checkpointFolder, 'dir') ~= 7
    mkdir(checkpointFolder);
end

% Load the prescribed random samples for the selected gPC family.
switch fem.gPCtype
    case 'Hermite'
       load('sXi_randn.mat','sXi');
       sXi = sXi(1:fem.KL,1:params.MC);
    case 'Legendre'
       load('sXi_rand','sXi');
       sXi = sXi(1:fem.KL,1:params.MC);
    otherwise
       error('gPCtype not supported.')
end

sPsi = sample_Psi(params.normalize_cijk,fem.KL,dof.d,fem.NPK,params.MC,sXi,fem.gPCtype);

% Resume accumulated results when a compatible checkpoint is available.
if params.MC_resumeFromCheckpoint && exist(params.MC_checkpointFile, 'file') == 2
    load(params.MC_checkpointFile, 'completed_samples', 'usol_MC_sum', 'sQoI_u_MC');
    params.sample_no = completed_samples;
    fprintf('Resuming Monte-Carlo from sample %d of %d.\n', completed_samples, params.MC);
end

if completed_samples >= params.MC
    usol_MC = usol_MC_sum/params.MC;
    elapsedTime = toc(tstart);
    fprintf('Monte-Carlo already complete. Elapsed time: %.2f seconds\n', elapsedTime);
    return
end

startSample = completed_samples + 1;
avgTimePerSample = 0;
runSampleCount = 0;

% Solve each sampled deterministic Navier-Stokes problem.
for i = startSample:params.MC
   if toc(tstart) >= params.MC_maxRuntimeSec
      fprintf('Reached MC time limit (%.2f seconds).\n', params.MC_maxRuntimeSec);
      break
   end

   mcStart = tic;
   params.sample_no = i;

   % Assemble the sampled stiffness matrix.
   fem.sA = sparse(dof.nv_b,dof.nv_b);
   for j = 1:length(fem.A)
      fem.sA = fem.sA + fem.A{j}*sPsi(j,i);
   end
   fprintf('sample %d out of %d', i, params.MC)
   [fem.usol_stokes, fem.stokes_mat, fem.stokes_rhs]  = solve_stokes_det_mono(fem, dof);

   % Use the Stokes state to initialize the deterministic NS solve.
   usol = solve_NS_det_mono(fem, params, dof);

   % Accumulate stochastic coefficients and record the requested QoIs.
   usol_MC_sum = usol_MC_sum + repmat(usol,1,dof.d)*diag(sPsi(1:dof.d,i));
   sQoI_u_MC(:,i) = usol(params.QoI_dofs);
   completed_samples = i;

   % Save a checkpoint after each completed sample.
   save(params.MC_checkpointFile, 'completed_samples', 'usol_MC_sum', 'sQoI_u_MC');

   runSampleCount = runSampleCount + 1;
   mcElapsedTime = toc(mcStart);
   avgTimePerSample = avgTimePerSample + (mcElapsedTime - avgTimePerSample) / runSampleCount;
   fprintf(' - Sample %d completed in %.2f seconds\n', i, mcElapsedTime);
   fprintf(' - Estimated remaining time: %.2f seconds\n', (params.MC - i)*avgTimePerSample);
end

if completed_samples > 0
    usol_MC = usol_MC_sum/completed_samples;
else
    usol_MC = usol_MC_sum;
end

elapsedTime = toc(tstart);
if completed_samples == params.MC
    fprintf('Monte-Carlo Completed! Elapsed time: %.2f seconds\n', elapsedTime);
else
    fprintf('Monte-Carlo paused at %d/%d samples. Elapsed time: %.2f seconds\n', ...
            completed_samples, params.MC, elapsedTime);
end

end
