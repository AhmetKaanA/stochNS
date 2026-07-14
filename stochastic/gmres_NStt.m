function [sol_u,sol_p,rel_residuals, ranks] = gmres_NStt(fem, params, conv_mat, dof, fu, fp, tol, m, it_p, uzero)
% GMRES_NSTT Right-preconditioned TT-GMRES for the NS Picard correction.
%
% Solves the linearized Navier-Stokes correction system with the convection
% operator frozen in conv_mat. Velocity and pressure are stored as separate
% TT tensors throughout the Krylov iteration.
%
% Inputs:
%   fem       FEM, boundary, and operator data
%   params    Solver and TT truncation parameters
%   conv_mat  Frozen convection operator data from conv_SGtt
%   dof       Degree-of-freedom sizes
%   fu, fp    Velocity and pressure right-hand sides in TT format
%   tol       Relative outer GMRES tolerance
%   m         Maximum number of outer GMRES iterations
%   it_p      Retained for compatibility with existing solver calls
%   uzero     Retained for compatibility with existing solver calls
%
% Outputs:
%   sol_u, sol_p     Velocity and pressure corrections in TT format
%   rel_residuals    Outer residuals and inner preconditioner residuals
%   ranks            TT rank history [u_r1, u_r2, p_r1, p_r2]
%
% Requires givapp.m. See IFISS gmres_r.m for the full-vector analogue.
% Ahmet Aydin, June 2025.

eps_rel = params.tol_round_outer;
params.eps_rel = eps_rel;
tol_gmres_SGtt_inner_rel = params.tol_gmres_SGtt_inner;

% Each Picard correction solve starts from zero.
sol_u0 = tt_zeros(fu.n);
sol_p0 = tt_zeros(fp.n);
ru = fu;
rp = fp;
ru = round(ru,eps_rel);
rp = round(rp,eps_rel);

nr = sqrt(norm(ru)^2+norm(rp)^2);
nr0 = nr;
k = 0;

rel_residuals = zeros(params.maxit_gmres_SGtt,params.maxit_gmres_SGtt_inner+1);
ranks = [];
sol_u = sol_u0;
sol_p = sol_p0;

if nr0 == 0
    return
end

% Arnoldi and Givens data for the coupled velocity-pressure Krylov basis.
h = zeros(m+1,m);
c = zeros(m,1);
s = zeros(m,1);
beta = nr*eye(m+1,1);
vu = cell(m+1,1); zu = cell(m,1);
vp = cell(m+1,1); zp = cell(m,1);
vu{1} = ru/nr;
vp{1} = rp/nr;

% Outer TT-GMRES iteration.
while nr>nr0*tol && k<m
    k = k+1;

    % Apply the right preconditioner and then the frozen Oseen operator.
    [zu{k}, zp{k}, rel_residual_inner] = prec_SGtt(vu{k},vp{k},fem, params,dof,conv_mat);
    [xu,xp] = matvec_NS_SGtt(zu{k},zp{k},fem,conv_mat, dof);

    if params.relative_roundQ
        eps_rel = (nr/nr0) * params.tol_round_outer;
        params.eps_rel = eps_rel;
        params.tol_gmres_SGtt_inner = (nr/nr0) * tol_gmres_SGtt_inner_rel;
    end
    xu = round(xu,eps_rel);
    xp = round(xp,eps_rel);

    % Orthogonalize against the existing coupled velocity-pressure basis.
    xu_old = xu;
    xp_old = xp;
    for j = 1:k
        h(j,k) = dot(vu{j},xu_old)+dot(vp{j},xp_old);
        xu = xu - h(j,k)*vu{j};
        xp = xp - h(j,k)*vp{j};
    end

    xu = round(xu,eps_rel);
    xp = round(xp,eps_rel);

    % Normalize the next Arnoldi vector.
    h(k+1,k) = sqrt(norm(xu)^2+norm(xp)^2);
    if h(k+1,k) ~= 0
        vu{k+1} = xu/h(k+1,k);
        vp{k+1} = xp/h(k+1,k);
    end

    % Apply Givens rotations to update the small least-squares problem.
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

    % Build the current TT correction from the preconditioned basis.
    y = h(1:k,1:k)\beta(1:k);
    du = zu{1}*y(1);
    dp = zp{1}*y(1);
    for j = 2:k
        du = du + zu{j}*y(j);
        dp = dp + zp{j}*y(j);
    end
    sol_u = sol_u0 + du;
    sol_p = sol_p0 + dp;
    sol_u = round(sol_u,eps_rel);
    sol_p = round(sol_p,eps_rel);

    % Recompute the true residual after TT rounding.
    [prod_u,prod_p] =  matvec_NS_SGtt(sol_u, sol_p,fem,conv_mat,dof);
    ru = fu - prod_u;
    rp = fp - prod_p;
    ru = round(ru,eps_rel);
    rp = round(rp,eps_rel);

    nr_new = sqrt(norm(ru)^2+norm(rp)^2);
    fprintf('Outer iter:%5d, residual:%12.4e, (r1,r2,s1,s2): %5d %5d %5d %5d\n',k,nr_new/nr0,sol_u.r(2),sol_u.r(3),sol_p.r(2),sol_p.r(3));
    ranks = [ranks; [sol_u.r(2),sol_u.r(3),sol_p.r(2),sol_p.r(3)]];
    if nr_new>nr % stagnation
        break;
    end
    nr = nr_new;
    rel_residuals(k,1) = nr/nr0;
    rel_residuals(k,2:end) = rel_residual_inner;
end
