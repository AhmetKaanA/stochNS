function [usol_SGtt,rel_residuals] = solve_stokes_SGtt(fem, params, dof, usol_det)
% SOLVE_STOKES_SGTT Solves the stochastic Stokes system in TT format.
% Builds the time/gPC/semi-discrete operators, solves with TT-GMRES, and
% returns the velocity-pressure gPC coefficients in standard matrix form.
%
% Ahmet Aydin Feb, 2025.

tstart = tic;

% Apply boundary conditions and build the SG operators used by TT-GMRES.
[Mt, At, Bt, Mw, Aw, Bw] = flowbc_unsteady_SG(fem.G, fem.A, fem.B, fem.bound, fem.bc, dof);
fem.Bt = Bt; fem.Mt = Mt; fem.At = At;

f_par_u_tt = tt_tensor({Mw, -fem.gPC_bndVec, fem.t_mat*fem.t_bndVec});
f_par_p_tt = tt_tensor({Bw, -fem.gPC_bndVec, fem.t_bndVec});

for i = 1:dof.ne
    f_par_u_tt = f_par_u_tt + tt_tensor({Aw{i}, -fem.cijk(:,:,i)*fem.gPC_bndVec, fem.t_bndVec});
end

switch params.precon_type_SGtt
    case 1
        % No preconditioning
        params = [];
    case {3,4}
        % LSC preconditioning
        Minv = spdiags(1./spdiags(Mt,0),0,dof.nv,dof.nv);
        fem.Minv = Minv;
        fem.BMinvB = Bt*Minv*Bt';
    otherwise
        error('Unsupported SGtt preconditioner type. Use 1 for none or 3/4 for LSC-based preconditioning.');
end

[sol_u,sol_p, rel_residuals] = gmres_tt_stokes(fem, params, dof, f_par_u_tt, f_par_p_tt,params.tol_gmres_SGtt,params.maxit_gmres_SGtt,0, usol_det);

% Convert TT outputs from velocity/pressure x gPC x time to time-stacked rows.
usol_SG_vel = reshape(full(sol_u), dof.nv,10, dof.nt);
usol_SG_vel = permute(usol_SG_vel, [1,3,2]);
usol_SG_vel = reshape(usol_SG_vel, dof.nv*dof.nt, 10);

usol_SG_pres = reshape(full(sol_p), dof.np,10, dof.nt);
usol_SG_pres = permute(usol_SG_pres, [1,3,2]);
usol_SG_pres = reshape(usol_SG_pres, dof.np*dof.nt, 10);

usol_SGtt = [usol_SG_vel;usol_SG_pres];

elapsedTime = toc(tstart);
fprintf('SGFEM Completed! Elapsed time: %.2f seconds\n', elapsedTime);

return % End of function
