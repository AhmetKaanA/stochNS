function [sol_u, rel_residual_inner] = gmres_tt_stokes_inner(fem, params, dof, fu, conv_mat)
% gmres_tt_stokes_inner Right-preconditioned GMRES for a TT velocity block.
%
% Solves A*sol_u = fu from a zero initial guess. The operator and
% preconditioner are applied by matvec_SGtt_inner and prec_SGtt_inner.
%
% Inputs:
%   fem       FEM and stochastic Galerkin operator data
%   params    inner GMRES and TT-rounding settings
%   dof       degree-of-freedom data
%   fu        TT right-hand side ordered as [time, stochastic, velocity]
%   conv_mat  optional convection data for preconditioner
%
% Outputs:
%   sol_u                approximate velocity solution in TT format
%   rel_residual_inner   relative residual history; unused entries are zero
%
%  See IFISS function: gmres_r.m for comparison. Requires givapp.m.
%  Based on {Algorithm 4.2}[Su, Elman 2020]
%  by Ahmet Aydin, 2025.

% Solver controls and zero initial guess.
eps_rel = params.tol_round_inner;
sol_u0 = tt_zeros(fu.n);
ru = round(fu, eps_rel);
nr = norm(ru);
nr0 = nr;
k = 0;
rel_residual_inner = zeros(params.maxit_gmres_SGtt_inner,1);

% Tolerances above 0.9 are initially treated as zero. Relative rounding
% restores the requested value after the first accepted iteration; without
% relative rounding, zero remains active for the entire GMRES cycle.
if params.tol_gmres_SGtt_inner > 0.9
    tol = 0;
else
    tol = params.tol_gmres_SGtt_inner;
end
m = params.maxit_gmres_SGtt_inner;

% Arnoldi basis, Hessenberg matrix, and Givens-rotation workspace.
h = zeros(m+1,m);
c = zeros(m,1);
s = zeros(m,1);
zu = cell(m,1);
beta = nr*eye(m+1,1);  % nr times the first Euclidean basis vector
vu = cell(m+1,1);
vu{1} = ru/nr;

% Right-preconditioned TT-GMRES iteration.
while nr > nr0*tol && k < m
    k = k + 1;

    % Tighten TT rounding in proportion to the current relative residual.
    if params.relative_roundQ
        eps_rel = (nr/nr0) * params.tol_round_inner;
    end

    % Apply the right preconditioner followed by the velocity-block operator.
    zu{k} = prec_SGtt_inner(vu{k}, fem, params, conv_mat, dof);
    xu = matvec_SGtt_inner(zu{k}, fem, dof, conv_mat);
    xu = round(xu, eps_rel);

    % Classical Gram-Schmidt uses the unmodified product for all projections.
    xu_old = xu;
    for j = 1:k
        h(j,k) = dot(vu{j},xu_old);
        xu = xu - h(j,k)*vu{j};
    end
    xu = round(xu, eps_rel);

    % Normalize the next Arnoldi vector when its norm is nonzero.
    h(k+1,k) = norm(xu);
    if h(k+1,k) ~= 0
        vu{k+1} = xu/h(k+1,k);
    end

    % Apply previous Givens rotations, then eliminate the new subdiagonal.
    if k > 1
        h(1:k,k) = givapp(c(1:k-1),s(1:k-1),h(1:k,k),k-1);
    end
    nu = norm(h(k:k+1,k));
    if nu ~= 0
        c(k) = conj(h(k,k)/nu);
        s(k) = -h(k+1,k)/nu;
        h(k,k) = c(k)*h(k,k)-s(k)*h(k+1,k);
        h(k+1,k) = 0;
        beta(k:k+1) = givapp(c(k),s(k),beta(k:k+1),1);
    end

    % Solve the projected problem and combine the preconditioned basis vectors.
    y = h(1:k,1:k)\beta(1:k);
    du = zu{1}*y(1);
    for j = 2:k
        du = du + zu{j}*y(j);
    end
    sol_u = sol_u0 + du;
    sol_u = round(sol_u, eps_rel);

    % Recompute the residual so convergence reflects TT rounding errors.
    prod_u = matvec_SGtt_inner(sol_u, fem, dof, conv_mat);
    ru = fu - prod_u;
    ru = round(ru, eps_rel);

    nr_new = norm(ru);
    % Treat any increase in the rounded residual as stagnation.
    if nr_new > nr
        break
    end
    nr = nr_new;
    rel_residual_inner(k) = nr_new/nr0;
    if params.relative_roundQ
        tol = params.tol_gmres_SGtt_inner;
    end
end


% Report the final explicitly computed residual and the two internal TT ranks.
fprintf('Inner iter:%5d,  residual:%12.4e, r1:%5d,  r2:%5d, \n',k,nr_new/nr0,sol_u.r(2),sol_u.r(3));
end
