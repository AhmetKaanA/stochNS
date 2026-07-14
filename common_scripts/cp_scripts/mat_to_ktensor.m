function T = mat_to_ktensor(D_cells, H_cells, N_cells)
% mat_to_ktensor Build a Tensor Toolbox operator from matrix-factor cells.
%
% Forms the exact sum
%   T = sum_{a,b} kron(D_cells{a}, H_cells{a,b}, N_cells{b})
% as a ktensor whose factors contain column-vectorized matrices.
%
% Inputs:
%   D_cells  1-by-A cell array of nD-by-nD matrices
%   H_cells  A-by-B cell array of nH-by-nH matrices
%   N_cells  1-by-B cell array of nN-by-nN matrices
%
% Output:
%   T        ktensor with A*B Kronecker terms
%
% by Ahmet Aydin 2025

% Read the number of terms represented by the first and third modes.
A = numel(D_cells);
B = numel(N_cells);

% Vectorize each matrix factor for Tensor Toolbox.
d_vec = cell(A,1);
for a = 1:A
    d_vec{a} = D_cells{a}(:);
end

h_vec = cell(A,B);
for a = 1:A
    for b = 1:B
        h_vec{a,b} = H_cells{a,b}(:);
    end
end

n_vec = cell(B,1);
for b = 1:B
    n_vec{b} = N_cells{b}(:);
end

% Build the sum of Kronecker terms as one ktensor.
for a = 1:A
    for b = 1:B
        if a+b == 2
            T = ktensor({d_vec{1}, h_vec{1,1}, n_vec{1}});
        else
            T = T + ktensor({d_vec{a}, h_vec{a,b}, n_vec{b}});
        end
    end
end
end
