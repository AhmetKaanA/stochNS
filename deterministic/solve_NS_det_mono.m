function usol = solve_NS_det_mono(fem, params, dof)
% SOLVE_STOKES_Det_mono Solves the deterministic Navier-Stokes problem
% Uses all at once system. Intended for sampling methods.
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

conv_mat = cell(dof.nt,1);                       % convection matrix
delta_fut = cell(dof.nt,1);                      % affect of the convection matrix on the boundary
usol_b = zeros(dof.nv_b,1);                      % velocity solution with boundary nodes
%usol_b(fem.bound_xy) = fem.bc;                   % impose boundary
%conditions  %Changed on 4/6 to check difference in MC vs SGTT
usol = fem.usol_stokes;                          % initial guess (solution to stokes problem)

% Iteration 0
iter_picard = 0;
for j = 1:dof.nt
   usol_b(fem.interior) = fem.usol_stokes((j-1)*dof.nv +1:j*dof.nv);                                         % Update the velocity solution with boundary nodes
   usol_b(fem.bound_xy) = fem.bc*fem.t_bndVec(j);                   % impose boundary conditions%Changed on 4/6 to check difference in MC vs SGTT
   conv_mat{j} = navier_q2(fem.xy,fem.mv,usol_b,0);                                 % Calculate convection matrix
   conv_mat{j} = blkdiag(conv_mat{j},conv_mat{j});
   conv_mat{j}(fem.bound_xy,:) = [];                                                  % Remove rows
   delta_fut{j} = -conv_mat{j}(:,fem.bound_xy)*fem.bc*fem.t_bndVec(j);                                         % Calculate the affect of the convection matrix on the boundary
   conv_mat{j}(:,fem.bound_xy) = [];                                                  % Remove columns
end

ns_update_mat = [blkdiag(conv_mat{:}), sparse(dof.nv*dof.nt,dof.np*dof.nt);...
               sparse(dof.np*dof.nt,dof.nv*dof.nt), sparse(dof.np*dof.nt,dof.np*dof.nt)];          % Update matrix for the Navier-Stokes system

ns_update_rhs = [cell2mat(delta_fut); sparse(dof.np*dof.nt,1)];
residual =  ns_update_rhs - ns_update_mat*fem.usol_stokes;                                   % Calculate the residual
norm_residual = norm(residual);                                        % Calculate the norm of the residual

while norm_residual > params.tol_MC_picard*norm(fem.stokes_rhs + ns_update_rhs) && iter_picard < params.maxit_MC_picard
   iter_picard = iter_picard + 1;
   usol_delta = (fem.stokes_mat + ns_update_mat) \ residual;
   usol = usol + usol_delta;

   for j = 1:dof.nt
      usol_b(fem.interior) = usol((j-1)*dof.nv +1:j*dof.nv);                                         % Update the velocity solution with boundary nodes
      usol_b(fem.bound_xy) = fem.bc*fem.t_bndVec(j);                   % impose boundary conditions%Changed on 4/6 to check difference in MC vs SGTT
      conv_mat{j} = navier_q2(fem.xy,fem.mv,usol_b,0);                                 % Calculate convection matrix
      conv_mat{j} = blkdiag(conv_mat{j},conv_mat{j});
      conv_mat{j}(fem.bound_xy,:) = [];                                                  % Remove rows
      delta_fut{j} = -conv_mat{j}(:,fem.bound_xy)*fem.bc*fem.t_bndVec(j);                                         % Calculate the affect of the convection matrix on the boundary
      conv_mat{j}(:,fem.bound_xy) = [];                                                  % Remove columns
   end

   ns_update_mat = [blkdiag(conv_mat{:}), sparse(dof.nv*dof.nt,dof.np*dof.nt);...
               sparse(dof.np*dof.nt,dof.nv*dof.nt), sparse(dof.np*dof.nt,dof.np*dof.nt)];          % Update matrix for the Navier-Stokes system

   ns_update_rhs = [cell2mat(delta_fut); sparse(dof.np*dof.nt,1)];

   residual = (fem.stokes_rhs + ns_update_rhs) - (fem.stokes_mat + ns_update_mat)*usol;                                   % Calculate the residual
   norm_residual = norm(residual);                                        % Calculate the norm of the residual

   fprintf('Sample %d, Picard iteration %d, residual: %e\n', params.sample_no, iter_picard, norm_residual)
end
return
