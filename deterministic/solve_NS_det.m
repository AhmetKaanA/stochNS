function [usol_det_base, time_steps_det, usol_det, time_steps] = solve_NS_det(fem, params, dof)
% SOLVE_STOKES_Det Solves the deterministic stokes problem
% and refines the solution steps for the stochastic problem
% Solves Steady Stokes
% Input:
%   fem:          struct containing FEM and gPC expansion data
%   params:       struct containing the parameters for the problem
%   dof:          struct containing the degrees of freedom
% Output:
%     usol_det_base:    solution to deterministic problem
%     time_steps_det:   time steps for deterministic problem
%     usol_det:         refined solution to deterministic problem
%     time_steps:       refined time steps for deterministic problem
%
% Ahmet Aydin Dec, 2024.


%% Solve deterministic system %%
tstart = tic; % Start the timer
deterministicFileName = [params.dataFileName, '_deterministic.mat'];
if ~isfolder(fullfile(params.folder, 'results', 'deterministic'))
   mkdir(fullfile(params.folder, 'results', 'deterministic'));
end
cd results/deterministic
if isfile(deterministicFileName) % Check if the deterministic file exists
   load(deterministicFileName, 'usol_det_base', 'time_steps_det')  % Load the deterministic file
   fprintf('Existing Deterministic file loaded\n')
   cd(params.folder)
else
   % Call the deterministic solver script to generate the file
   tstart_det = tic;
   fprintf('\nDeterministic file not found. Generating deterministic file.\n')
   uzero = zeros(size(fem.f)); AxB = 'defaultAxB';
   [time_steps_det,usol_det_base,~,~] = bs_stabtrNS(fem.qmethod,params.time_dep,fem.xy,...
							fem.mv,fem.bound,fem.A{1},fem.B,sparse(fem.np,fem.np),fem.G,AxB,...
							uzero,params.dtzero,params.tfinal,params.tol_det,...
							params.nstar,0,params.max_timesteps);
 %  time_steps_det = time_steps_det(2:end); usol_det_base(:,1) = uzero;
   save(deterministicFileName, 'usol_det_base', 'time_steps_det') % Save the deterministic file
   cd(params.folder)
   etoc_det = toc(tstart_det);
   fprintf('Deterministic file generated in %8.3e seconds\n\n',etoc_det)
end
if params.refineQ
   %% Refine time steps and interpolate solutions %%
   cd results/deterministic
   if isfile([deterministicFileName, '_refined.mat'])    % Check if the refined file exists
      load([deterministicFileName, '_refined.mat'], 'time_steps', 'usol_det')  % Load the refined file
      fprintf('Existing Refined solutions loaded\n')
      cd(params.folder)
   else
      % Generate the refined time steps and solutions
      time_steps = repelem(time_steps_det(1:end)/params.expand_factor, params.expand_factor);   % refined time steps
      sol_weights = linspace(0,1,params.expand_factor+1);                % weights for interpolation
      sol_weights = sol_weights(2:end);                           % remove the first weight (0 and 1 cannot be together) to avoid duplicate solutions

      usol_det = [];
      for i = 1:length(time_steps_det)
         usol_det = [usol_det, usol_det_base(:,i) + sol_weights .* (usol_det_base(:,i+1) - usol_det_base(:,i))];  % Interpolate the solutions
      end

      % Save the refined time steps and solutions
      save([deterministicFileName, '_refined.mat'], 'time_steps', 'usol_det');
      fprintf('Refined time steps and solutions saved to \n');
      cd(params.folder)
   end
else
   time_steps = time_steps_det;
   usol_det = usol_det_base;
end

elapsedTime = toc(tstart);                % End the timer
fprintf('Sequential deterministic problem setup COMPLETED! Elapsed time: %.2f seconds\n', elapsedTime);


return
