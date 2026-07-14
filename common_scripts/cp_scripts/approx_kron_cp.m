function lower_DHN = approx_kron_cp(T, dof, cprank)
% approx_kron_cp approximate a three-way operator with a CP model.
%
% T contains vectorized matrix factors for the time, stochastic, and spatial
% modes. CP-ALS fits the requested rank, then its factors are reshaped back
% into matrix factors for TT matvecs.
%
% Inputs:
%   T       Tensor Toolbox tensor or ktensor to approximate
%   dof     dimensions with fields nt, d, and nv
%   cprank  requested CP rank
%
% Output:
%   lower_DHN  cell array {D, H, N, lambda, cprank}, where D, H, and N
%              have sizes nt-by-nt, d-by-d, and nv-by-nv per rank term
%
% Requires Tensor Toolbox (cp_als). The factor dimensions in T must match
% the dimensions supplied by dof.
%
% by Ahmet Aydin 2025

% Read the matrix dimensions represented by each tensor mode.
nD = dof.nt;
nH = dof.d;
nN = dof.nv;

% Fit the requested CP rank.
opts = struct('tol',1e-4,'maxiters',10,'printitn',1);
P = cp_als(T, cprank, opts);

% Reshape vectorized CP factors into matrix factors.
U = P.U;
lmd = P.lambda;
D0 = reshape(U{1}, [nD, nD, cprank]);
H0 = reshape(U{2}, [nH, nH, cprank]);
N0 = reshape(U{3}, [nN, nN, cprank]);

lower_DHN = {D0, H0, N0, lmd, cprank};
end
