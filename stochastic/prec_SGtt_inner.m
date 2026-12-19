function zu = prec_SGtt_inner(u, fem, params, conv_mat, dof)
% PREC_SGTT_INNER Preconditioner for the velocity block of stochastic Navier-Stokes equations in TT format
%
% INPUT:
%         u         velocity solution in TT format to be preconditioned
%         fem       structure containing FEM and tensor matrices
%         params    structure containing solver parameters and preconditioner options
%         conv_mat  structure containing convection matrices (can be empty)
%         dof       structure containing degrees of freedom information
%
% OUTPUT:
%         zu        preconditioned velocity vector in TT format
%
% Available preconditioner types (controlled by params.precon_type_SGtt_inner):
%   1: No preconditioning (identity)
%   2: Simple preconditioning: (T ⊗ I ⊗ M)^{-1}
%   3: Approximate inverse with Neumann series for spatial matrices
%   4: Advanced approximation using convection matrix information
%   5: Neumann series approximation
%   6: CP rank-one preconditioner (default)
%
% Ahmet Aydin, January 2025.

switch params.precon_type_SGtt_inner
        case 1
                % No preconditioning
                zu = u;
        case 2
                % cheapest Preconditioning (T x I x M)^{-1}
                zu = mtt(u, 3, fem.Mt, 'div');
                %zu = mtt(zu, 1, fem.t_mat, 'div');
                zu = mtt(zu, 1, fem.t_mat_inv);
        case 3
                zu = mtt(u, 3, (1/params.avg_timestep)*fem.Mt + fem.At{1}, 'div');
                zu = mtt(zu, 1, fem.lower_t_mat);
        case 4
                % Mean Precon from Su,Elman
                Nv0 = sparse(dof.nv,dof.nv);
                if ~isempty(conv_mat)
                        w = conv_mat.w;
                        Nv = conv_mat.Nv;
                        wc1 = core(w,1);
                        wc2 = core(w,2);
                        wgt =squeeze(mean(wc1,2))'*reshape(wc2(:,1,:),w.r(2),w.r(3)); %changed to fix error ahmet I am not sure correct version
                        for i = 1:w.r(3)
                                Nv0 = Nv0 + Nv{i}*wgt(i);
                        end
                end
                F0 = (1/params.avg_timestep)*fem.Mt + fem.At{1} + Nv0;
                zu = mtt(u, 3, F0, 'div');
                zu = mtt(zu, 1, fem.lower_t_mat);
        case 5
                % Neumann series approximation using convection matrix information
                % Option compared in the paper (truncated Neumann series).
                zu = mtt(u, 3, fem.Mt, 'div');
                zu = mtt(zu, 1, fem.t_mat_inv);
                max_iter = 5; % number of terms in power series
                Ktemp = zu; % K^n * temp
                Ktempsum = 0;
                n_zu = norm(zu);
                for i = 1:max_iter
                        core_temp = core(Ktemp);
                        Ktemp_next = 0;
                        for j = 1:fem.HAt_sum_lr{5}
                                temp2 = fem.HAt_sum_lr{4}(j) * tt_matvec(fem.HAt_sum_lr{1}(:,:,j), fem.HAt_sum_lr{2}(:,:,j), fem.HAt_sum_lr{3}(:,:,j), core_temp);
                                temp2 = tt_matvec(fem.t_mat_inv, fem.gPC_id, fem.Minv, core(temp2));
                                Ktemp_next = Ktemp_next + temp2;
                        end
                        if isfield(fem, 'conv_sum_lr')
                                for j = 1:fem.conv_sum_lr{5}
                                        temp2 = fem.conv_sum_lr{4}(j) * tt_matvec(fem.conv_sum_lr{1}(:,:,j), fem.conv_sum_lr{2}(:,:,j), fem.conv_sum_lr{3}(:,:,j), core_temp);
                                        temp2 = tt_matvec(fem.t_mat_inv, fem.gPC_id, fem.Minv, core(temp2));
                                        Ktemp_next = Ktemp_next + temp2;
                                end
                        end
                        Ktemp_next = round(0.1*Ktemp_next, params.tol_round_inner);
                        Ktemp = -Ktemp_next;
                        Ktempsum = Ktempsum + Ktemp;
                        Ktempsum = round(Ktempsum, params.tol_round_inner);
                        % Check convergence (optional)
                        if norm(Ktemp)/n_zu < 1e-1
                                %disp(['Converged after ', num2str(i), ' iterations', ' with norm: ', num2str(norm(Ktemp)/n_zu)]);
                                break;
                        end
                end
                zu = zu+Ktempsum;
                zu = round(zu, params.tol_round_inner);
        case 6
                % CP rank-one preconditioner: inverse of the rank-one CP
                % approximation F1 x F2 x F3 of the velocity block
                % (fem.tst_sum_lr, computed in solve_NS_SGtt).
                zu = (1/fem.tst_sum_lr{4}(1)) * mtt(u, 1, fem.tst_sum_lr{1}(:,:,1), 'div');
                zu = mtt(zu, 2, fem.tst_sum_lr{2}(:,:,1), 'div');
                zu = mtt(zu, 3, fem.tst_sum_lr{3}(:,:,1), 'div');
        otherwise
                error('Unknown preconditioner type')
end


end % end of function