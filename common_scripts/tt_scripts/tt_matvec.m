function c = tt_matvec(A1,A2,A3,a)
% tt_matvec Apply a three-mode Kronecker operator to TT cores.
%
% Computes the TT representation of
%   (A1 kron A2 kron A3) * a.
%
% Inputs:
%   A1, A2, A3  matrices for the three TT modes
%   a           cell array containing the three input TT cores
%
% Output:
%   c           resulting TT tensor
%
% A2 must preserve the middle mode size in the current implementation.

% Apply the first and third mode factors directly.
c_cores = cell(3,1);
c_cores{1} = A1*a{1};
c_cores{3} = A3*a{3};

% Apply the middle factor after combining the two TT-rank dimensions.
[n,r1,r2] = size(a{2});
c_cores{2} = reshape(A2*reshape(a{2},n,r1*r2),n,r1,r2);

% Construct the result as a TT tensor.
c = tt_tensor(c_cores);

end
