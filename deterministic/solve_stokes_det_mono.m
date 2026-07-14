function [usol,stokes_mat,stokes_rhs] = solve_stokes_det_mono(fem, dof)
% SOLVE_STOKES_Det_mono Solves the sdeterministic stokes problem
% Uses all at once system. Intended for sampling methods.
% Solves Steady Stokes
% Input:
%   fem:          struct containing FEM and gPC expansion data
%   dof:          struct containing the degrees of freedom
% Output:
%     usol:       solution to deterministic problem
%     stokes_mat  matrix of the Stokes system
%     stokes_rhs  right hand side of the Stokes system
%
% Ahmet Kaan Aydin Feb, 2025

[Mt, At, Bt, fmz, faz, fbz] = flowbc_unsteady_stokes(fem.G, fem.sA, fem.B, fem.bound, fem.bc);      % Impose boundary condition

fut_full = -(kron(fem.t_bndVec,faz)+kron(fem.t_mat*fem.t_bndVec,fmz));
fpt_full = -kron(fem.t_bndVec,fbz);

stokes_mat = [kron(fem.t_mat,Mt)+kron(fem.t_id,At),kron(fem.t_id,Bt)';kron(fem.t_id,Bt),sparse(dof.nt*dof.np,dof.nt*dof.np)];
stokes_rhs = [fut_full;fpt_full];
usol = stokes_mat\stokes_rhs;                % Solve the Stokes system (direct solver)

return
