function [f,g] = matvec_NS_SGtt(u,p,fem,conv_mat,dof)
% MATVEC_NS_SGTT computes the matrix-vector product for the
% unsteady Navier-Stokes equations in TT stochastic form.
%
% input:
%         u         velocity solution in TT form
%         p         pressure solution in TT form
%         fem       structure containing the matrices of the system and preconditioner
%         conv_mat  structure containing the convective term
%         dof       structure containing the degrees of freedom
% output:
%         f,g       prod vector in TT form
%
% Notes:
%   - Full stochastic expansion is used.
%
% Ahmet Aydin, April 2025.

approx_sytemQ = 0;
% get cores
u_cores = core(u);

% prod g
g = mtt(u,3,fem.Bt);

% prod f
f = mtt(p,3,fem.Bt');
f = f + tt_matvec(fem.t_mat, fem.gPC_id, fem.Mt, u_cores);

if approx_sytemQ
    for j = 1:fem.HAt_sum_lr{5}
        f = f + fem.HAt_sum_lr{4}(j) * tt_matvec(fem.HAt_sum_lr{1}(:,:,j), fem.HAt_sum_lr{2}(:,:,j), fem.HAt_sum_lr{3}(:,:,j), u_cores);
    end
    fconv = 0;
    if isfield(fem, 'conv_sum_lr')
        for j = 1:fem.conv_sum_lr{5}
            fconv = fconv + fem.conv_sum_lr{4}(j) * tt_matvec(fem.conv_sum_lr{1}(:,:,j), fem.conv_sum_lr{2}(:,:,j), fem.conv_sum_lr{3}(:,:,j), u_cores);
        end
    end
else
    for i = 1:dof.ne
        f = f + tt_matvec(fem.t_id, fem.cijk(:,:,i), fem.At{i}, u_cores);
    end

    w1 = core(conv_mat.w,1);
    Ng = conv_mat.Ng;
    Nv = conv_mat.Nv;
    [s1,s2] = size(Ng);
    p1 = u.r(2);
    p2 = u.r(3);
    fc1 = zeros(dof.nt,s1*p1);
    fc2 = zeros(dof.d,s1*p1,s2*p2);
    fc3 = zeros(dof.nv,s2*p2);
    % matvec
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
    % update
    fconv = tt_tensor({fc1;fc2;fc3});
end

f = f + fconv;

end % end of function