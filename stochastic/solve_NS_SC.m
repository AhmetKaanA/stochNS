function [usol_SC, sQoI_u_SC] = solve_NS_SC(fem, params, dof)
% solve_NS_SC Sparse-grid stochastic collocation solver for Navier-Stokes.
%
% Builds a quadrature rule for the selected gPC family, solves one
% deterministic problem at each collocation point, and projects the results
% back onto the gPC basis.
%
% Inputs:
%   fem       FEM and stochastic Galerkin data, including gPC information
%   params    collocation accuracy, normalization, and QoI settings
%   dof       degree-of-freedom data
%
% Outputs:
%   usol_SC       projected stochastic solution in coefficient form
%   sQoI_u_SC     raw QoI values at each collocation point; use wPsi for
%                 weighted statistics
%
% by Ahmet Aydin, 2025.

% Track the overall runtime of the collocation solve.
tstart = tic;
params.SampleMethod = 'SC';

% Each column stores one gPC coefficient of the time-dependent
% velocity-pressure solution.
usol_SC = zeros(dof.nt*(dof.nv+dof.np), dof.d);
params.sample_no = 0;

% Build the one-dimensional quadrature rule for the selected gPC family.
switch fem.gPCtype
    case 'Hermite'
       QQ = PolynomialChaos.quadratureRules('Hermite', params.acc);
    otherwise
       error('gPCtype not supported.')
end

% Construct sparse-grid collocation nodes and weights.
[qXi, wPsi] = PolynomialChaos.sparseGrid(fem.KL, params.acc, QQ);
qXi = qXi';
nqp = length(wPsi);

% Evaluate the gPC basis at all collocation points once up front.
qPsi = sample_Psi(params.normalize_cijk,fem.KL,dof.d,fem.NPK,nqp,qXi,fem.gPCtype);
sQoI_u_SC = NaN(length(params.QoI_dofs), nqp);
avgTimePerSample = 0;

% Solve the deterministic problem at each collocation point.
for i = 1:nqp
    scSampleStart = tic;
    params.sample_no = i;

    % Assemble the sampled stiffness matrix.
    fem.sA = sparse(dof.nv_b,dof.nv_b);
    for j = 1:length(fem.A)
        fem.sA = fem.sA + fem.A{j}*qPsi(j,i);
    end
    fprintf('sample %d out of %d', i, nqp)

    % Use the Stokes solve to initialize the deterministic NS solve.
    [fem.usol_stokes, fem.stokes_mat, fem.stokes_rhs]  = solve_stokes_det_mono(fem, dof);
    usol = solve_NS_det_mono(fem, params, dof);

    % Project this collocation solution onto the gPC basis and record QoIs.
    usol_SC = usol_SC + repmat(usol,1,dof.d)*diag(wPsi(i)*qPsi(1:dof.d,i));
    sQoI_u_SC(:,i) = usol(params.QoI_dofs);

    % Report timing and the estimated remaining work.
    sampleElapsedTime = toc(scSampleStart);
    avgTimePerSample = avgTimePerSample + (sampleElapsedTime - avgTimePerSample) / i;
    fprintf(' - Sample %d completed in %.2f seconds\n', i, sampleElapsedTime);
    fprintf(' - Estimated remaining time: %.2f seconds\n', (nqp - i)*avgTimePerSample);

end

elapsedTime = toc(tstart);
fprintf('Stochastic Collocation Completed! Elapsed time: %.2f seconds\n', elapsedTime);

end
