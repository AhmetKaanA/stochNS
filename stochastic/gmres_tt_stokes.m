function [sol_u, sol_p, rel_residuals] = gmres_tt_stokes(fem, params, dof, fu, fp, tol, m, uzero)
% gmres_tt_stokes Right-preconditioned GMRES for the coupled TT Stokes system.
%
% Solves the velocity-pressure saddle-point system using separate TT tensors.
% The initial pressure is zero; params.InitMeanUzeroQ controls whether the
% velocity starts from zero or from a deterministic initial guess.
%
% Inputs:
%   fem       FEM and stochastic Galerkin operator data
%   params    GMRES, preconditioner, and TT-rounding settings
%   dof       degree-of-freedom data
%   fu, fp    TT right-hand sides ordered as [time, stochastic, spatial]
%   tol       relative outer GMRES tolerance
%   m         maximum number of outer iterations
%   uzero     boundary-inclusive deterministic velocity; after removing
%             fem.bound_xy it must contain dof.nv*dof.nt values
%
% Outputs:
%   sol_u, sol_p     velocity and pressure solutions in TT format
%   rel_residuals    each accepted outer iteration stores its residual
%                    followed by the inner history; unused entries are zero
%
% Requires TT-Toolbox, givapp, matvec_SGtt, and prec_SGtt.
% Ahmet Aydin, February 2025.

% Build the initial velocity iterate.
sol_u0 = tt_zeros(fu.n);
if params.InitMeanUzeroQ
    % Remove boundary values and lift the deterministic velocity into the
    % stochastic TT ordering [time, stochastic basis, velocity].
    uzero(fem.bound_xy,:) = [];
    uzero = kron(fem.gPC_bndVec,uzero);
    uzero = reshape(uzero, dof.nv, dof.d, dof.nt);
    uzero = reshape(permute(uzero, [3,2,1]),[],1);
    sol_u0 = tt_tensor(uzero, 1e-6, size(fu));
end

% Start pressure from zero and form the residual of the complete initial state.
sol_p0 = tt_zeros(fp.n);
[prod_u0, prod_p0] = matvec_SGtt(sol_u0, sol_p0, fem, dof);
ru = fu - prod_u0;
rp = fp - prod_p0;
nr = sqrt(norm(ru)^2 + norm(rp)^2);
nr0 = nr;
k = 0;
rel_residuals = zeros(params.maxit_gmres_SGtt,params.maxit_gmres_SGtt_inner+1);

% Initialize TT rounding and pass its initial tolerance to the preconditioner.
eps_rel = params.tol_round_outer;
params.eps_rel = eps_rel;

% Arnoldi basis, Hessenberg matrix, and Givens-rotation workspace.
h = zeros(m+1,m);
c = zeros(m,1);
s = zeros(m,1);
beta = nr*eye(m+1,1);  % nr times the first Euclidean basis vector
vu = cell(m+1,1);
zu = cell(m,1);
vp = cell(m+1,1);
zp = cell(m,1);
vu{1} = ru/nr;
vp{1} = rp/nr;

% Coupled right-preconditioned TT-GMRES iteration.
while nr > nr0*tol && k < m
    k = k + 1;

    % Apply the right preconditioner followed by the Stokes operator.
    [zu{k}, zp{k}, rel_residual_inner] = prec_SGtt(vu{k}, vp{k}, fem, params, dof, []);
    [xu, xp] = matvec_SGtt(zu{k}, zp{k}, fem, dof);

    % Tighten TT rounding in proportion to the current relative residual.
    if params.relative_roundQ
        eps_rel = (nr/nr0) * params.tol_round_outer;
    end
    xu = round(xu, eps_rel);
    xp = round(xp, eps_rel);

    % Classical Gram-Schmidt in the coupled velocity-pressure inner product.
    xu_old = xu;
    xp_old = xp;
    for j = 1:k
        h(j,k) = dot(vu{j},xu_old) + dot(vp{j},xp_old);
        xu = xu - h(j,k)*vu{j};
        xp = xp - h(j,k)*vp{j};
    end
    xu = round(xu, eps_rel);
    xp = round(xp, eps_rel);

    % Normalize the next coupled Arnoldi vector when its norm is nonzero.
    h(k+1,k) = sqrt(norm(xu)^2 + norm(xp)^2);
    if h(k+1,k) ~= 0
        vu{k+1} = xu/h(k+1,k);
        vp{k+1} = xp/h(k+1,k);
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
    dp = zp{1}*y(1);
    for j = 2:k
        du = du + zu{j}*y(j);
        dp = dp + zp{j}*y(j);
    end
    sol_u = sol_u0 + du;
    sol_p = sol_p0 + dp;
    sol_u = round(sol_u, eps_rel);
    sol_p = round(sol_p, eps_rel);

    % Recompute the residual so convergence reflects TT rounding errors.
    [prod_u, prod_p] = matvec_SGtt(sol_u, sol_p, fem, dof);
    ru = fu - prod_u;
    rp = fp - prod_p;
    ru = round(ru, eps_rel); flag_u = 0;
    rp = round(rp, eps_rel); flag_p = 0;

    nr_new = sqrt(norm(ru)^2 + norm(rp)^2);
    fprintf(['Outer iter:%5d, residual:%12.4e, ', ...
        '(r1,r2,s1,s2): %5d %5d %5d %5d\n'], ...
        k,nr_new/nr0,sol_u.r(2),sol_u.r(3),sol_p.r(2),sol_p.r(3));

    % Stop if the recomputed rounded residual increases.
    if flag_u == 1 && flag_p == 1
        break;
    elseif nr_new > nr
        flag = 2;
        break;
    end
    nr = nr_new;

    % Store the outer residual followed by the inner-preconditioner history.
    rel_residuals(k,1) = nr/nr0;
    rel_residuals(k,2:end) = rel_residual_inner;
end
end
