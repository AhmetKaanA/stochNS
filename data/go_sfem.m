function fem = go_sfem(params)
% go_sfem Build stochastic Galerkin FEM data for the narrow channel.
%
% Reads physical, mesh, and stochastic settings from params, assembles the
% narrow-channel finite-element operators and gPC coupling tensors, and
% saves the resulting fem structure in mdata.
%
% Required params fields:
%   normalize_cijk, U, L, Re, b_out, viscosity
%   nc, grid_type, q_in, enclosed, distribution
%   KL, P, CoV, relCorrLx, relCorrLy
%
% Requires sfemNarrowChannelDomain, sfemMatrices, compute_cijk, and the
% supporting IFISS/data routines. Based on IFISS 3.2.

% Read the physical and mesh settings.
normalize_cijk = params.normalize_cijk;
U = params.U;
L = params.L;
Re = params.Re;
b_out = params.b_out;
viscosity = params.viscosity;
nc = params.nc;
grid_type = params.grid_type;
q_in = params.q_in;
enclosed = params.enclosed;

% This generator intentionally supports one domain.
domain_type = 'NarrowChannel';
if isfield(params, 'domain_type') && ~strcmp(params.domain_type, domain_type)
    error('go_sfem supports only the NarrowChannel domain.');
end

% Read the stochastic-field settings.
distribution = params.distribution;
KL = params.KL;
P = params.P;
CoV = params.CoV;
relCorrLx = params.relCorrLx;
relCorrLy = params.relCorrLy;
qmethod = q_in - 1;

fprintf('\nBuilding narrow-channel stochastic FEM data.\n');
fprintf('Grid level: %i, grid type: %i, element type: %i\n', ...
    nc, grid_type, q_in);
fprintf('Mean viscosity: %.6g\n', viscosity);

% Generate the narrow-channel mesh and boundary data.
[mv,xy,x,y,bndxy,bnde,obs,bound,mbound] = ...
    sfemNarrowChannelDomain(nc, grid_type, b_out);

% A zero stochastic dimension or expansion order gives the mean problem.
if KL == 0 || P == 0
    KL = 0;
    P = 0;
    distribution = 'mean';
    fprintf('Using the deterministic mean problem.\n');
end

% Select the polynomial family and expansion order for the random field.
switch distribution
    case 'mean'
        PK = 0;
        NPK = 1;
        gPCtype = 'Hermite';
    case 'uniform'
        gPCtype = 'Legendre';
        NPK = KL + 1;
        lower_bound = viscosity*(1 - sqrt(12)/2*CoV);
        if lower_bound <= 0
            error('The lower bound of the uniform viscosity field must be positive.');
        end
        PK = [];
    case 'lognormal'
        gPCtype = 'Hermite';
        PK = 2*P;
        NPK = factorial(KL + PK)/(factorial(KL)*factorial(PK));
    otherwise
        error('Unsupported distribution: %s', distribution);
end

% Build stochastic Galerkin coupling coefficients.
NP = factorial(KL + P)/(factorial(KL)*factorial(P));
if P == 0
    cijk = 1;
else
    cijk = compute_cijk(normalize_cijk, KL, NP, NPK, gPCtype);
end
cij = cijk(:,:,1);
cii = diag(cij)';

% Store the hierarchical gPC block structure used by downstream routines.
if P > 0
    bsize = zeros(P + 1, 1);
    for ip = 0:P
        bsize(ip + 2) = bsize(1) + ...
            factorial(KL - 1 + ip)/factorial(KL - 1)/factorial(ip);
    end
    bsize = bsize(2:end);
    bs = cell(P,1);
    bs{1} = [bsize(1), bsize(2)];
    for i = 2:P
        bs{i} = [sum(bs{i-1}), bsize(i + 1)];
    end
else
    bs = [];
end
hs.P = P;
hs.bs = bs;

% Assemble the stochastic finite-element matrices.
[A,B,Q,G,Bx,By,f,g,x,y,xy,xyp,mp,map] = ...
    sfemMatrices(qmethod, x, y, xy, mv, bound, viscosity, distribution, ...
    KL, PK, CoV, relCorrLx, relCorrLy);

% Record dimensions and all data needed by the stochastic solvers.
nv = length(f)/2;
np = length(g);
fem.U = U;
fem.L = L;
fem.Re = Re;
fem.b_out = b_out;
fem.viscosity = viscosity;
fem.nc = nc;
fem.grid_type = grid_type;
fem.q_in = q_in;
fem.domain_type = domain_type;
fem.enclosed = enclosed;
fem.qmethod = qmethod;
fem.distribution = distribution;
fem.gPCtype = gPCtype;
fem.normalize_cijk = normalize_cijk;
fem.cijk = cijk;
fem.cij = cij;
fem.cii = cii;
fem.hs = hs;
fem.KL = KL;
fem.P = P;
if strcmp(distribution, 'lognormal')
    fem.PK = PK;
end
fem.NPK = NPK;
fem.NP = NP;
fem.CoV = CoV;
fem.relCorrLx = relCorrLx;
fem.relCorrLy = relCorrLy;
fem.A = A;
fem.B = B;
fem.Q = Q;
fem.G = G;
fem.Bx = Bx;
fem.By = By;
fem.f = f;
fem.g = g;
fem.x = x;
fem.y = y;
fem.xy = xy;
fem.xyp = xyp;
fem.mp = mp;
fem.mv = mv;
fem.map = map;
fem.bndxy = bndxy;
fem.bnde = bnde;
fem.obs = obs;
fem.bound = bound;
fem.mbound = mbound;
fem.nv = nv;
fem.np = np;

% Build a descriptive data-file name and save the FEM structure.
prefix = 'sfemChannel_';
name = strcat(prefix, 'nc', num2str(nc), ...
    '_b', num2str(b_out), '_Re', num2str(Re), '_', ...
    distribution, '_KL', num2str(KL));
if strcmp(distribution, 'lognormal')
    name = strcat(name, 'PK', num2str(PK));
end
name = strcat(name, 'P', num2str(P), '_CoV', num2str(CoV*100));
fem.name = name;

if isfield(params, 'folder')
    dataFolder = fullfile(params.folder, 'mdata');
else
    dataFolder = 'mdata';
end
if exist(dataFolder, 'dir') ~= 7
    mkdir(dataFolder);
end
savefile = fullfile(dataFolder, name);
if exist([savefile, '.mat'], 'file') == 2
    answer = input(sprintf('Overwrite %s.mat? [y/N]: ', savefile), 's');
    if ~strcmpi(answer, 'y')
        savefile = [savefile, '_', datestr(now, 'yyyymmdd_HHMMSS')];
    end
end
save(savefile, 'fem');
fprintf('Saved FEM data to %s.mat\n', savefile);
end
