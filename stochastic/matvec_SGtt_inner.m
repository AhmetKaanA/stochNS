function f = matvec_SGtt_inner(u, fem, dof, conv_mat)
% MATVEC_SGTT_INNER Matrix-vector multiplication for the velocity block of
% stochastic Navier-Stokes equations in Tensor Train format
%
% INPUT:
%         u         velocity solution in TT format
%         fem       structure containing system matrices (t_mat, gPC_id, Mt, At, etc.)
%         dof       structure containing degrees of freedom information
%         conv_mat  structure containing convection matrices (can be empty)
%
% OUTPUT:
%         f         result of matrix-vector multiplication in TT format:
%                   f = (T⊗I⊗M)u + (I⊗H⊗A)u + (convection terms)
%
% This function computes the action of the velocity block operator on a velocity
% vector in TT format. It is used within the inner GMRES solver for the stochastic
% Navier-Stokes system.
% uses low rank operators for cheaper operations. Consider the commented part for full rank.
%
% Ahmet Aydin, January 2025.

u_cores = core(u);      % Extract the cores of the TT tensor

% prod f
f = tt_matvec(fem.t_mat, fem.gPC_id, fem.Mt, u_cores);



for j = 1:fem.HAt_sum_lr{5}
    f = f + fem.HAt_sum_lr{4}(j) * tt_matvec(fem.HAt_sum_lr{1}(:,:,j), fem.HAt_sum_lr{2}(:,:,j), fem.HAt_sum_lr{3}(:,:,j), u_cores);
end

fconv = 0;
if isfield(fem, 'conv_sum_lr')
    for j = 1:fem.conv_sum_lr{5}
        fconv = fconv + fem.conv_sum_lr{4}(j) * tt_matvec(fem.conv_sum_lr{1}(:,:,j), fem.conv_sum_lr{2}(:,:,j), fem.conv_sum_lr{3}(:,:,j), u_cores);
    end
end

f = f + fconv;

%! Following is the operations with full system.
% for i = 1 %:dof.ne
%    f = f + tt_matvec(fem.t_id, fem.cijk(:,:,i), fem.At{i}, u_cores);
% end
% 
% if ~isempty(conv_mat)
% 
%     w1 = core(conv_mat.w,1);
%     Ng = conv_mat.Ng;
%     Nv = conv_mat.Nv;
%     [s1,s2] = size(Ng);
%     p1 = u.r(2);
%     p2 = u.r(3);
%     fc1 = zeros(dof.nt,s1*p1);
%     fc2 = zeros(dof.d,s1*p1,s2*p2);
%     fc3 = zeros(dof.nv,s2*p2);
%     % matvec
%     for i = 1:s1
%         fc1(:,(i-1)*p1+1:i*p1) = w1(:,:,i)'.*u_cores{1};
%     end
%     for j = 1:s2
%         for i = 1:s1
%             fc2(:,(i-1)*p1+1:i*p1,(j-1)*p2+1:j*p2) = ...
%                 reshape(Ng{i,j}*reshape(u_cores{2},dof.d,p1*p2),dof.d,p1,p2);
%         end
%         fc3(:,(j-1)*p2+1:j*p2) = Nv{j}*u_cores{3};
%     end
%     % update
%     fconv = tt_tensor({fc1;fc2;fc3});
%     f = f + fconv;
% end
end % end of function