function [mz, az, bz, mw, aw, bw] = flowbc_unsteady_SG(m,a,b,bound,bc,dof)
% (i) Computes affect of the inflow boundary conditions on each matrix
% (ii) Removes the boundary nodes from the matrices
%   [mz, az, bz, mw, aw, bw] = flowbc_unsteady_SG(m,a,b,bound,bc, dof)
%   input
%          m          velocity mass matrix
%          a          vector diffusion matrix (stochoastic cell structure)
%          b          divergence matrix
%          bound      boundary vertex vector
%          bc         boundary condition vector
%          dof        degree of freedom structure
%   output
%          mz         velocity mass matrix (interior)
%          az         vector diffusion matrix (interior) - (stochoastic cell structure)
%          bz         divergence matrix (interior)
%          mw         mass matrix affecting boundary conditions
%          aw         vector diffusion matrix affecting boundary conditions (stochoastic cell structure)
%          bw         divergence matrix affecting boundary conditions
%
% Ahmet Aydin January 2025.

az = a; mz = m; bz=b;
aw = cell(size(a));
bound_xy = [bound;bound + dof.nvtx];    % boundary nodes for x and y components

mz(bound_xy,:) = [];                    % remove rows for mass

mw = mz(:,bound_xy)*bc;                 % mass matrix affecting boundary conditions
bw = bz(:,bound_xy)*bc;                 % divergence matrix affecting boundary conditions

mz(:,bound_xy) = [];                    % remove columns for mass
bz(:,bound_xy) = [];                    % remove columns for divergence


for i = 1:length(a)
    az{i}(bound_xy,:) = [];             % remove rows for diffusion
    aw{i} = az{i}(:,bound_xy)*bc;       % diffusion matrix affecting boundary conditions
    az{i}(:,bound_xy) = [];             % remove columns for diffusion
end

end % end function