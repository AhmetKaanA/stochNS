function [mz, az, bz, fmz, faz, fbz] = flowbc_unsteady_stokes(mass_mat, a,b,bound,bc)
% (i) Computes effect of the inflow boundary conditions on each matrix
% (ii) Removes the boundary nodes from the matrices
%   [mz, az, bz, fmz, faz, fbz] = flowbc_unsteady_stokes(mass_mat,a,b,bound,bc)
%   input
%          mass_mat   velocity mass matrix
%          a          vector diffusion matrix
%          b          divergence matrix
%          bound      boundary vertex vector
%          bc         boundary condition vector
%   output
%          mz         velocity mass matrix (interior)
%          az         vector diffusion matrix (interior)
%          bz         divergence matrix (interior)
%          fmz        mass matrix effect on boundary conditions
%          faz        vector diffusion matrix effect on boundary conditions
%          fbz        divergence matrix effect on boundary conditions
%
% Ahmet Aydin January 2025.

nu = length(a);
nvtx = nu/2; 
bound_xy = [bound;bound+nvtx];

az = a;
bz = b;
mz = mass_mat;

%% remove rows
az(bound_xy,:) = [];
mz(bound_xy,:) = [];

%% impose boundary condition via columns
faz = az(:,bound_xy)*bc;
fmz = mz(:,bound_xy)*bc;
fbz = bz(:,bound_xy)*bc;

%% remove columns
az(:,bound_xy) = [];
mz(:,bound_xy) = [];
bz(:,bound_xy) = [];

end % end function
