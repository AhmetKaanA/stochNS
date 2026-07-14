function [f,g] = matvec_SGtt(u,p,fem,dof)
% MATVEC_SGTT Matrix-vector multiplication for stochastic Navier-Stokes equations in TT format
% Computes the action of the saddle-point system matrix on velocity and pressure vectors
% in Tensor Train format.
%
% INPUT:
%         u       velocity solution in TT format
%         p       pressure solution in TT format
%         fem     structure containing the system matrices (At, Bt, Mt, etc.)
%         dof     structure containing degrees of freedom information
%
% OUTPUT:
%         f       velocity block result of matrix-vector product in TT format
%         g       pressure block result of matrix-vector product in TT format
%
% This function is used within the GMRES solver for the stochastic Navier-Stokes
% system to compute residuals and perform Krylov iterations.
%
% Ahmet Aydin, January 2025.

    u_cores = core(u);  % Extract the cores of the TT tensor for velocity

    g = mtt(u,3,fem.Bt);  % pressure block: g = B * u

    % Compute the velocity block
    f = mtt(p,3,fem.Bt');
    f = f + tt_matvec(fem.t_mat, fem.gPC_id, fem.Mt, u_cores);

    for i = 1:dof.ne
        f = f + tt_matvec(fem.t_id, fem.cijk(:,:,i), fem.At{i}, u_cores);
    end

end % end of function