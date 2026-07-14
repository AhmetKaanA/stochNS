function tt = mtt(tt,k,mat,op)
% mtt Multiply or solve a TT tensor along one mode.
%
% Inputs:
%   tt   TT tensor
%   k    mode index
%   mat  matrix applied from the left
%   op   'mul' (default) or 'div' for a left solve
%
% Output:
%   tt   updated TT tensor
%
% This is a left-multiplication variant of the TT-Toolbox ttm operation.
% For 'div', mat must be square and nonsingular.
%
% Ahmet Aydin 2025

% Extract and reshape the selected TT core into a matrix.
cr=tt.core;
if (size(cr,1) == 1)
  cr=cr.'; %This procedure needs "column" cr
end
ps=tt.ps;
d=tt.d;
n=tt.n;
r=tt.r;
m=size(mat,1);
crx=cr(ps(k):ps(k+1)-1);
crx=reshape(crx,[r(k),n(k),r(k+1)]);
crx=permute(crx,[2,1,3]); 
crx=reshape(crx,[n(k),r(k)*r(k+1)]);

% Apply the requested matrix operation.
if ~exist('op','var') || strcmp(op,'mul')
    crx=mat*crx;
elseif strcmp(op,'div')  % mat must be square
    crx=mat\crx;
else
    error('invalid op variable')
end

% Restore the core layout and update the selected mode size.
crx=reshape(crx,[m,r(k),r(k+1)]);
crx=permute(crx,[2,1,3]);
cr=[cr(1:ps(k)-1);crx(:);cr(ps(k+1):end)];
n(k)=m;
tt.n=n;
tt.r=r;
tt.ps=cumsum([1;n.*r(1:d).*r(2:d+1)]);
tt.core=cr;
end
