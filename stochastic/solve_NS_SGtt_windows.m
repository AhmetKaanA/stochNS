function [usol_SGtt, info] = solve_NS_SGtt_windows(fem, params, dof, usol_det, windows)
% solve_NS_SGtt_windows TT-SGFEM on consecutive time windows.
%
% The time grid params.time_steps is split into windows. Each window is one
% all-at-once TT solve (solve_NS_SGtt). The last velocity of a window is the
% initial condition of the next one.
%
% Initial Picard iterate and stopping test of a window:
%   - with fem.Umean, fem.Pmean (mean trajectory on the same grid, interior
%     velocity nv-by-nt and pressure np-by-nt, from solve_NS_det_seq): the
%     mean trajectory in the first gPC mode, plus the higher gPC modes of the
%     previous window's last time level, held constant in time. Picard
%     then stops relative to the residual of the mean trajectory;
%   - otherwise: Stokes solve in the first window (as solve_NS_SGtt), and the
%     previous final state held constant in time in later windows.
%
% Inputs:
%   fem, params, dof   as for solve_NS_SGtt, with the time operators of the
%                      whole grid (setup_time_matrices)
%   usol_det           deterministic velocity (only passed through)
%   windows            cell array of index vectors, a partition of 1:dof.nt
%                      into consecutive steps (see time_windows)
%
% Outputs:
%   usol_SGtt   coefficient matrix ordered as [space*time, gPC mode]
%   info        struct array, one entry per window: steps, wall time, final
%               TT ranks, residual and rank histories of the window solve
%
% by Ahmet Aydin, 2026.

tstart = tic;
nt = dof.nt; nv = dof.nv; np = dof.np; d = dof.d;
tau = params.time_steps(:)';
dbnd = fem.t_mat*fem.t_bndVec;      % difference quotient of the boundary ramp, whole grid
Mt = flowbc_unsteady_SG(fem.G, fem.A, fem.B, fem.bound, fem.bc, dof);

usol_vel = zeros(nv, nt, d);
usol_pres = zeros(np, nt, d);
info = struct('steps', {}, 'wall', {}, 'ranks', {}, 'rel_res', {}, 'rank_hist', {});
sol_u = []; sol_p = [];
use_mean = isfield(fem, 'Umean') && ~isempty(fem.Umean);

for w = 1:numel(windows)
    idx = windows{w}(:)';
    m = numel(idx);
    twin = tic;

    % Time operators of this window.
    femw = fem; paramsw = params; dofw = dof;
    dofw.nt = m;
    paramsw.time_steps = tau(idx);
    paramsw.avg_timestep = mean(tau(idx));
    femw.t_mat = diag(1./tau(idx)) - diag(1./tau(idx(2:end)), -1);
    femw.t_id = speye(m);
    femw.t_bndVec = fem.t_bndVec(idx);
    femw.t_dbndVec = dbnd(idx);
    femw.lower_t_mat = tril(ones(m, m));
    femw.diag_t_mat = diag(tau(idx));
    femw.t_mat_inv = femw.lower_t_mat * femw.diag_t_mat;

    init = [];
    if w > 1
        % Last time level of the previous window as a (chaos x space) TT; it
        % enters the first time row of this window as (1/tau_1) M u_prev.
        [gu, su] = last_time_level(sol_u);
        [gp, sp] = last_time_level(sol_p);
        e1 = zeros(m,1); e1(1) = 1/tau(idx(1));
        femw.f_ic_u_tt = tt_tensor({e1; gu; Mt*su});
    end
    if use_mean
        % Mean-informed start: mean trajectory in the first gPC mode, plus
        % the higher modes of the previous final state held constant.
        init.sol_u = mean_part(fem.Umean(:, idx), d);
        init.sol_p = mean_part(fem.Pmean(:, idx), d);
        % Picard stops relative to the residual of the mean trajectory.
        init.ref_u = init.sol_u;
        init.ref_p = init.sol_p;
        if w > 1
            gu(1,1,:) = 0; gp(1,1,:) = 0;
            init.sol_u = round(init.sol_u + tt_tensor({ones(m,1); gu; su}), 1e-8);
            init.sol_p = round(init.sol_p + tt_tensor({ones(m,1); gp; sp}), 1e-8);
        end
    elseif w > 1
        % Previous final state held constant in time.
        init.sol_u = tt_tensor({ones(m,1); gu; su});
        init.sol_p = tt_tensor({ones(m,1); gp; sp});
    end

    fprintf('\n=== Window %d of %d: steps %d-%d, dt in [%.2e, %.2e] ===\n', ...
        w, numel(windows), idx(1), idx(end), min(tau(idx)), max(tau(idx)));
    if isempty(usol_det), udet = []; else, udet = usol_det(:, idx); end
    [usol_w, rel_res, rank_hist, sol_u, sol_p] = solve_NS_SGtt(femw, paramsw, dofw, udet, init);

    usol_vel(:, idx, :) = reshape(usol_w(1:nv*m, :), nv, m, d);
    usol_pres(:, idx, :) = reshape(usol_w(nv*m+1:end, :), np, m, d);

    info(w).steps = idx;
    info(w).wall = toc(twin);
    info(w).ranks = [sol_u.r(2), sol_u.r(3), sol_p.r(2), sol_p.r(3)];
    info(w).rel_res = rel_res;
    info(w).rank_hist = rank_hist;
    fprintf('=== Window %d done in %.1f s, ranks (u1,u2,p1,p2) = %s ===\n', w, info(w).wall, mat2str(info(w).ranks));
end

usol_SGtt = [reshape(usol_vel, nv*nt, d); reshape(usol_pres, np*nt, d)];
fprintf('Windowed SGFEM completed: %d windows, %.2f seconds\n', numel(windows), toc(tstart));

end

function x = mean_part(X, d)
% TT of a deterministic space-time field (n x m) placed in the first gPC mode.
[Us, S, Vs] = svd(X, 'econ');
sv = diag(S);
r = max(1, nnz(sv > 1e-8*sv(1)));
g = zeros(d, r, r);
g(1,:,:) = eye(r);
x = tt_tensor({Vs(:,1:r)*S(1:r,1:r); g; Us(:,1:r)});
end

function [g, s] = last_time_level(x)
% Chaos core (d x 1 x r2) and space core (n x r2) of the last time level.
c = core(x);
[dd, r1, r2] = size(c{2});
g = reshape(permute(c{2}, [1 3 2]), dd*r2, r1) * c{1}(end, :).';   % contract the time rank
g = reshape(g, dd, 1, r2);
s = c{3};
end
