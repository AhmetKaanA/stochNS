function [nparams,df] = conv_SGtt(fem, params, dof, usol)
% conv_update  constructs convection matrix and its update for rhs
%   [nparams,df] = conv_update(fem, params, dof, usol);
%   inputs:
%       fem         struct containing FEM data
%       params      struct containing the parameters for the problem
%       dof         struct containing the degrees of freedom
%       usol        solution for convection matrix\
%   outputs:
%       nparams     convection data
%       df          update for rhs
%
% by Ahmet Aydin March 2025.


% get ranks and cores
% The form of the tensor is
%   First core:  dof.nv by r1
%   Second core: r1 by dof.d by r2
%   Third core: r2 by dof.nt

usol = usol + tt_tensor({fem.t_bndVec;fem.gPC_bndVec;zeros(usol.n(3),1)}); % add boundary condition
rank_1 = usol.r(2);
rank_2 = usol.r(3);
usol_cores = core(usol);
nparams.w = usol; % store the wind velocity in nparams

% compute sums of stochastic matrices
% there are dof.ne stochastic matrices each of size dof.d by dof.d
% H_stoch_mat is a matrix such that each collumn corresponds to vectorization of each matrix
H_stoch_mat = reshape(fem.cijk,dof.d^2,dof.ne);
u_coremat_2 = reshape(usol_cores{2},dof.d,rank_1*rank_2); % second cores merged into matrix for ease of operations
core_prod_H = H_stoch_mat(:,1:dof.d)*u_coremat_2;  % Compute the Sum (u^(2) * H) %! I need to double check this myself
% restrict H to first dof.d terms (don't need to use terms that comes from lognormal expansion)

Ng = cell(rank_1,rank_2);
for j = 1:rank_2
    for i = 1:rank_1
        Ng{i,j} = reshape(core_prod_H(:,i+rank_1*(j-1)),dof.d,dof.d);
    end
end
nparams.Ng = Ng;

% construct Q2 convection matrix
u = zeros(dof.nv_b,rank_2);
u(fem.interior,:) = usol_cores{3};  % zero
u(fem.bound_xy,rank_2) = fem.bc;  % bc in the last column

Nv = cell(rank_2,1);
for i = 1:rank_2
    N = navier_q2(fem.xy,fem.mv,u(:,i),0);
    Nv{i} = [N,sparse(dof.nvtx,dof.nvtx);sparse(dof.nvtx,dof.nvtx),N];
end

% compute update for rhs
df1 = usol_cores{1}.*fem.t_bndVec;
df2 = zeros(dof.d,rank_1,rank_2);
df3 = zeros(length(fem.interior),rank_2);

for j = 1:rank_2
    for i = 1:rank_1
        df2(:,i,j) = -Ng{i,j}*fem.gPC_bndVec;  % subtract
    end
    df3(:,j) = Nv{j}(fem.interior,fem.bound_xy)*fem.bc;
    % restrict to interior nodes
    Nv{j}(fem.bound_xy,:) = [];
    Nv{j}(:,fem.bound_xy) = [];
end
df = tt_tensor({df1;df2;df3});
nparams.Nv = Nv;
