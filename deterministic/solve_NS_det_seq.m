function [U, Pr, npic] = solve_NS_det_seq(fem, params, dof, sA, tol)
% solve_NS_det_seq Sequential backward-Euler solve of a deterministic problem.
%
% Time stepping on the grid params.time_steps with Picard iteration at each
% step and sparse direct saddle-point solves. The discrete equations are
% those of the all-at-once system, so the result equals its solution for
% one sample of the viscosity.
%
% Inputs:
%   fem, params, dof   FEM data, time grid (params.time_steps, fem.t_bndVec)
%   sA                 viscosity matrix including boundary rows and columns
%                      (fem.A{1} for the mean problem)
%   tol                relative Picard update tolerance (default 1e-8)
%
% Outputs:
%   U      interior velocity, nv-by-nt
%   Pr     pressure, np-by-nt
%   npic   Picard iterations per step
if nargin < 5, tol = 1e-8; end
ii = fem.interior; ib = fem.bound_xy; nv = dof.nv; np = dof.np; nt = dof.nt;
M = fem.G; Mii = M(ii,ii); Mib = M(ii,ib)*fem.bc;
Aii = sA(ii,ii); Aib = sA(ii,ib)*fem.bc;
Bi = fem.B(:,ii); Bb = fem.B(:,ib)*fem.bc;
tau = params.time_steps; g = fem.t_bndVec;
U = zeros(nv,nt); Pr = zeros(np,nt); npic = zeros(1,nt);
uprev = zeros(nv,1); gprev = 0; ub = zeros(dof.nv_b,1); Z = sparse(np,np);
for j = 1:nt
    u = uprev; f0 = Mii*uprev/tau(j) - Mib*(g(j)-gprev)/tau(j) - Aib*g(j); fp = -Bb*g(j);
    for it = 1:50
        ub(ii) = u; ub(ib) = fem.bc*g(j);
        N = navier_q2(fem.xy, fem.mv, ub, 0); N = blkdiag(N,N);
        x = [Mii/tau(j) + Aii + N(ii,ii), Bi'; Bi, Z] \ [f0 - N(ii,ib)*fem.bc*g(j); fp];
        du = norm(x(1:nv)-u)/max(norm(x(1:nv)),realmin); u = x(1:nv);
        if du < tol, break; end
    end
    npic(j) = it; U(:,j) = u; Pr(:,j) = x(nv+1:end); uprev = u; gprev = g(j);
end
end
