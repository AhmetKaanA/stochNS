function [usol_SGtt,rel_res_cells, rank_cells] = solve_NS_SGtt(fem, params, dof, usol_det)
% solve_NS_SGtt solves the stochastic Navier-Stokes problem with TT-SGFEM.
%
% The solver first computes a stochastic Stokes state, then applies Picard
% corrections with a convection operator frozen at the current TT iterate.
%
% Inputs:
%   fem       FEM and stochastic Galerkin operator data
%   params    solver, preconditioner, and TT-rounding settings
%   dof       degree-of-freedom data
%   usol_det  deterministic velocity used for the optional initial guess
%
% Outputs:
%   usol_SGtt      coefficient matrix ordered as [space*time, gPC mode]
%   rel_res_cells  outer/inner GMRES residual histories by Picard step
%   rank_cells     TT rank histories [u_r1, u_r2, p_r1, p_r2]
%
% TT unknowns use the ordering:
%   mode 1: time
%   mode 2: stochastic gPC basis
%   mode 3: spatial velocity/pressure dofs
% Operators are assembled as separated Kronecker products over these modes.
%
% by Ahmet Aydin, 2025.

% Initialize timing and histories for the Stokes solve and Picard corrections.
tstart = tic;
rel_res_cells = cell(params.maxit_SGtt_picard+1,1);
rank_cells = cell(params.maxit_SGtt_picard+1,1);
tol_gmres_SGtt_rel = params.tol_gmres_SGtt;

%% impose boundary conditions and build the right-hand side
% Reduce the spatial matrices to interior velocity unknowns and move the
% effect of Dirichlet data to the right-hand side.
[fem.Mt, fem.At, fem.Bt, fem.Mw, fem.Aw, fem.Bw] = flowbc_unsteady_SG(fem.G, fem.A, fem.B, fem.bound, fem.bc, dof);
% Build the lifted TT right-hand side. The velocity block contains the
% time-derivative boundary forcing and the stochastic viscosity boundary
% forcing; the pressure block contains the divergence contribution.
f_par_u_tt = tt_tensor({fem.t_mat*fem.t_bndVec, -fem.gPC_bndVec, fem.Mw});
f_par_p_tt = tt_tensor({fem.t_bndVec, -fem.gPC_bndVec, fem.Bw});
for i = 1:dof.ne
    f_par_u_tt = f_par_u_tt + tt_tensor({fem.t_bndVec, -fem.cijk(:,:,i)*fem.gPC_bndVec, fem.Aw{i}});
end

% Collect the stochastic coupling matrices H_i = cijk(:,:,i), which are
% the stochastic factors in the separated diffusion operator.
H_cells = cell(1, dof.ne);
for iter_cp =1:dof.ne
    H_cells{1,iter_cp} = fem.cijk(:,:,iter_cp);
end

% Represent \sum_i (I_t \otimes H_i \otimes A_i) in separable Kronecker
% form, then compress it for repeated TT matvecs and preconditioning.
fem.HAt_sum_ktensor = mat_to_ktensor({fem.t_id}, H_cells, fem.At);
% CP approximation of the stochastic diffusion operator.
fprintf('Computing CP approximation of the stochastic diffusion operator...\n');
fem.HAt_sum_lr = approx_kron_cp(fem.HAt_sum_ktensor, dof, 3);
fem.id_ktensor = mat_to_ktensor({fem.t_mat}, {speye(dof.d)}, {fem.Mt});
if params.precon_type_SGtt_inner == 6
    % CP approximation of the time-mass plus diffusion operator.
    fprintf('Computing CP approximation of the time-mass plus diffusion operator...\n');
    fem.tst_sum_lr = approx_kron_cp(fem.id_ktensor + fem.HAt_sum_ktensor, dof, 1);
end

%% build preconditioner data
% Precompute the deterministic spatial ingredients required by the chosen
% block preconditioner.
switch params.precon_type_SGtt
    case 1
        % Identity preconditioning.
    case {3,4}
        % LSC pressure Schur-complement data.
        fem.Minv = spdiags(1./spdiags(fem.Mt,0),0,dof.nv,dof.nv);
        fem.BMinvB = fem.Bt*fem.Minv*fem.Bt';
    otherwise
        error('Unsupported SGtt preconditioner type. Use 1 for none or 3/4 for LSC-based preconditioning.');
end

%% solve the stochastic Stokes problem
% The resulting TT state is the starting point for Picard iteration.
[sol_u,sol_p, rel_residuals] = gmres_tt_stokes(fem, params, dof, f_par_u_tt, f_par_p_tt, params.tol_gmres_SGtt,params.maxit_gmres_SGtt, usol_det);

% Store the Stokes residual history and TT ranks.
rel_res_cells{1} = rel_residuals;
rank_cells{1} = [sol_u.r(2),sol_u.r(3),sol_p.r(2),sol_p.r(3)];

%% start Picard iterations
iter_picard = 0;
eps_rel = params.tol_round_gmres;

% Freeze the convective term at the current TT velocity and return both
% the separable operator data and the boundary contribution moved to the RHS.
[conv_mat,f_par_conv_tt] = conv_SGtt(fem, params, dof, sol_u);

wc1 = core(conv_mat.w,1);
u_rank_1 = conv_mat.w.r(2);
D_cells = cell(1, u_rank_1);
for i =1:u_rank_1
    D_cells{1,i} = wc1(1,:,i)'.*speye(dof.nt);
end

% Assemble and compress the frozen convection operator for TT matvecs.
fem.conv_sum_ktensor = mat_to_ktensor(D_cells, conv_mat.Ng, conv_mat.Nv);
if (params.precon_type_SGtt_inner == 6) || (~params.innerGmresQ)
    % CP approximation of the time-mass, diffusion, and convection operator.
    fprintf('Computing CP approximation of the frozen Oseen operator...\n');
    fem.tst_sum_lr = approx_kron_cp(fem.id_ktensor+fem.HAt_sum_ktensor+fem.conv_sum_ktensor, dof, 1);
end
% CP approximation of the frozen convection operator.
fprintf('Computing CP approximation of the frozen convection operator...\n');
fem.conv_sum_lr = approx_kron_cp(fem.conv_sum_ktensor, dof, 3);

% Apply the frozen Oseen operator and form its residual.
[prod_u,prod_p] = matvec_NS_SGtt(sol_u,sol_p,fem,conv_mat,dof);
% Velocity residual includes both the standard boundary forcing and the
% convection-induced boundary correction returned by conv_SGtt.
res_u = (f_par_u_tt+f_par_conv_tt) - prod_u;
res_p = f_par_p_tt - prod_p;
res_u = round(res_u,eps_rel);
res_p = round(res_p,eps_rel);

norm_res0 = sqrt(norm(f_par_u_tt)^2+norm(f_par_conv_tt)^2);
norm_residual = sqrt(norm(res_u)^2+norm(res_p)^2);
fprintf('Picard Iteration %d, Relative Residual: %.2e\n', iter_picard, norm_residual/norm_res0);
% Defect-correction loop: solve the frozen Oseen problem, update the state,
% and rebuild the convection operator.
while norm_residual > params.tol_SGtt_picard*norm_res0 && iter_picard < params.maxit_SGtt_picard
    iter_picard = iter_picard + 1;

    if ~ismember(params.precon_type_SGtt, [1, 3, 4])
        error('Unsupported SGtt preconditioner type. Use 1 for none or 3/4 for LSC-based preconditioning.');
    end
    fem.Np = [];
    % Solve the Oseen correction problem associated with the current frozen convection.
    [delta_sol_u,delta_sol_p, rel_residuals, ranks] = gmres_NStt(fem, params, conv_mat, dof, res_u, res_p,params.tol_gmres_SGtt,params.maxit_gmres_SGtt,0, usol_det);
    rel_res_cells{iter_picard+1} = rel_residuals;
    rank_cells{iter_picard+1} = ranks;

    % Picard update: add the linearized correction to the current iterate.
    sol_u = sol_u + delta_sol_u;
    sol_p = sol_p + delta_sol_p;
    if params.relative_roundQ
        % Optionally scale the truncation and Krylov tolerances with the
        % current nonlinear residual, so less work is spent far from the
        % fixed point.
        eps_rel = (norm_residual/norm_res0) * params.tol_round_gmres;
        params.tol_gmres_SGtt = (norm_residual/norm_res0) * tol_gmres_SGtt_rel;
    end

    % Recompress the updated TT iterates before assembling the next frozen
    % convection operator.
    sol_u = round(sol_u,eps_rel);
    sol_p = round(sol_p,eps_rel);

    % Reassemble the convection operator with the updated velocity iterate.
    [conv_mat, f_par_conv_tt] = conv_SGtt(fem, params, dof, sol_u);

    wc1 = core(conv_mat.w,1);
    u_rank_1 = conv_mat.w.r(2);
    D_cells = cell(1, u_rank_1);
    % Repeat the time-separation step for the refreshed wind field.
    for i =1:u_rank_1
        D_cells{1,i} = wc1(1,:,i)'.*speye(dof.nt);
    end

    % Refresh the separated convection operator used in matvecs and,
    % when requested, in the inner preconditioner model.
    fem.conv_sum_ktensor = mat_to_ktensor(D_cells, conv_mat.Ng, conv_mat.Nv);
    if (params.precon_type_SGtt_inner == 6) || (~params.innerGmresQ)
        % CP approximation of the updated time-mass, diffusion, and convection operator.
        fprintf('Computing CP approximation of the frozen Oseen operator...\n');
        fem.tst_sum_lr = approx_kron_cp(fem.id_ktensor+fem.HAt_sum_ktensor+fem.conv_sum_ktensor, dof, 1);
    end
    % CP approximation of the updated frozen convection operator.
    fprintf('Computing CP approximation of the frozen convection operator...\n');
    fem.conv_sum_lr = approx_kron_cp(fem.conv_sum_ktensor, dof, 3);

    % Recompute the nonlinear residual with the newly frozen convection term.
    [prod_u,prod_p] = matvec_NS_SGtt(sol_u,sol_p,fem,conv_mat,dof);
    res_u = (f_par_u_tt+f_par_conv_tt) - prod_u;
    res_p = f_par_p_tt - prod_p;
    res_u = round(res_u,eps_rel);
    res_p = round(res_p,eps_rel);

    norm_residual = sqrt(norm(res_u)^2+norm(res_p)^2);
    fprintf('Picard Iteration %d, Relative Residual: %.2e\n', iter_picard, norm_residual/norm_res0);
end

% Convert TT ordering [time, stochastic, space] to [space*time, gPC mode].
usol_SGtt_vel = reshape(full(sol_u), dof.nt, dof.d, dof.nv);
usol_SGtt_vel = permute(usol_SGtt_vel, [3,1,2]);
usol_SGtt_vel = reshape(usol_SGtt_vel, dof.nv*dof.nt, dof.d);

usol_SGtt_pres = reshape(full(sol_p), dof.nt, dof.d, dof.np);
usol_SGtt_pres = permute(usol_SGtt_pres, [3,1,2]);
usol_SGtt_pres = reshape(usol_SGtt_pres, dof.np*dof.nt, dof.d);

usol_SGtt = [usol_SGtt_vel;usol_SGtt_pres];

elapsedTime = toc(tstart);
fprintf('SGFEM Completed! Elapsed time: %.2f seconds\n', elapsedTime);

end
