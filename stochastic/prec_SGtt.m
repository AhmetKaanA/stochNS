function [zu, zp, rel_residual_inner] = prec_SGtt(u,p,fem, params,dof, conv_mat)
% prec_SGtt Right preconditioner for the coupled TT Stokes/NS system.
%
% Applies the selected pressure Schur-complement preconditioner and, when
% requested, the inner TT-GMRES solve for the velocity block.
%
% Inputs:
%   u, p      velocity and pressure vectors in TT format
%   fem       FEM and stochastic Galerkin operator data
%   params    solver and preconditioner settings
%   dof       degree-of-freedom data
%   conv_mat  optional convection data for the Navier-Stokes solve
%
% Outputs:
%   zu, zp                preconditioned velocity and pressure vectors
%   rel_residual_inner    inner GMRES residual history (zero if unused)
%
% Preconditioners (params.precon_type_SGtt):
%   1  identity
%   3  LSC mean preconditioner
%   4  LSC preconditioner with the full stochastic velocity block
%
% by Ahmet Aydin, 2025.

switch params.precon_type_SGtt
        case 1
                % Identity preconditioner.
                zu = u;
                zp = p;
                rel_residual_inner = 0;
        case 3
                % LSC mean preconditioner.
                xu = u;
                xp = p;
                zp =  mtt(xp, 3, fem.BMinvB, 'div');
                zp =  mtt(zp, 3, fem.Bt');
                zp =  mtt(zp, 3, fem.Minv);
                u_cores = core(zp);
                zp = tt_matvec(fem.t_mat, fem.gPC_id, fem.Mt, u_cores);

                for i = 1:fem.HAt_sum_lr{5}
                        zp = zp + fem.HAt_sum_lr{4}(i)* tt_matvec(fem.HAt_sum_lr{1}(:,:,i), fem.HAt_sum_lr{2}(:,:,i), fem.HAt_sum_lr{3}(:,:,i), u_cores);
                end
                if isfield(fem, 'conv_sum_lr')
                        for j = 1:fem.conv_sum_lr{5}
                                zp = zp + fem.conv_sum_lr{4}(j) * tt_matvec(fem.conv_sum_lr{1}(:,:,j), fem.conv_sum_lr{2}(:,:,j), fem.conv_sum_lr{3}(:,:,j), u_cores);
                        end
                end
                zp = round(zp, params.eps_rel);
                zp =  mtt(zp, 3, fem.Minv);
                zp =  mtt(zp, 3, fem.Bt);
                zp =  -mtt(zp, 3, fem.BMinvB, 'div');
                xu = xu - mtt(zp, 3, fem.Bt');
                if params.innerGmresQ
                        [zu, rel_residual_inner] = gmres_tt_stokes_inner(fem, params, dof, xu, conv_mat);
                else
                        xu = round(xu, params.eps_rel);
                        zu = (1/fem.tst_sum_lr{4}(1)) *mtt(xu, 1,  fem.tst_sum_lr{1}(:,:,1), 'div');
                        zu = mtt(zu, 2, fem.tst_sum_lr{2}(:,:,1), 'div');
                        zu = mtt(zu, 3, fem.tst_sum_lr{3}(:,:,1), 'div');
                        rel_residual_inner = 0;
                end
        case 4
                % LSC preconditioner using the full stochastic velocity block.
                xu = u;
                xp = p;
                zp =  mtt(xp, 3, fem.BMinvB, 'div');
                zp =  mtt(zp, 3, fem.Bt');
                zp =  mtt(zp, 3, fem.Minv);
                p1 = zp.r(2);
                p2 = zp.r(3);
                u_cores = core(zp);
                zp = tt_matvec(fem.t_mat, fem.gPC_id, fem.Mt, u_cores);

                for i = 1:dof.ne
                     zp = zp + tt_matvec(fem.t_id, fem.cijk(:,:,i), fem.At{i}, u_cores);
                end
                if ~isempty(conv_mat)
                        w1 = core(conv_mat.w,1);
                        Ng = conv_mat.Ng;
                        Nv = conv_mat.Nv;
                        [s1,s2] = size(Ng);
                        fc1 = zeros(dof.nt,s1*p1);
                        fc2 = zeros(dof.d,s1*p1,s2*p2);
                        fc3 = zeros(dof.nv,s2*p2);
                        % Apply the convection operator in TT factor form.
                        for i = 1:s1
                        fc1(:,(i-1)*p1+1:i*p1) = w1(:,:,i)'.*u_cores{1};
                        end
                        for j = 1:s2
                        for i = 1:s1
                                fc2(:,(i-1)*p1+1:i*p1,(j-1)*p2+1:j*p2) = ...
                                reshape(Ng{i,j}*reshape(u_cores{2},dof.d,p1*p2),dof.d,p1,p2);
                        end
                        fc3(:,(j-1)*p2+1:j*p2) = Nv{j}*u_cores{3};
                        end
                        % Add the convection contribution.
                        zp = zp + tt_tensor({fc1;fc2;fc3});
                end
                zp = round(zp, params.eps_rel);
                zp =  mtt(zp, 3, fem.Minv);
                zp =  mtt(zp, 3, fem.Bt);
                zp =  -mtt(zp, 3, fem.BMinvB, 'div');
                xu = xu - mtt(zp, 3, fem.Bt');
                [zu, rel_residual_inner] = gmres_tt_stokes_inner(fem, params, dof, xu, conv_mat);
        otherwise
                error('Unsupported SGtt preconditioner type. Use 1 for none or 3/4 for LSC-based preconditioning.')
end


end % end of function
