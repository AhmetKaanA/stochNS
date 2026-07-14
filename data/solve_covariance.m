function E = solve_covariance(xy,mv,Em,distribution,N,PK,CoV,CorrLx,CorrLy)
% function E = solve_covariance(xy,mv,Em,distribution,N,PK,CoV,CorrLx,CorrLy)
% Setup, solve the coefficients of lognormal expansion.
% ----------------------------------------------------------------------
% by Bedrich Sousedik, November 2013.


fprintf('\nSolving the covariance eigenvalue problem ...'), tic
% element coordinates (centers of elements)
exyz = xy(mv(:,end),:);
% element sizes (in x,y directions)
ehX = abs( xy((mv(:,3)),1) - xy((mv(:,1)),1) );
ehY = abs( xy((mv(:,4)),2) - xy((mv(:,1)),2) );
% element area (volume)
eV = ehX.*ehY;


% distance between elements
nelem = length(exyz);
xx = repmat(exyz(:,1)',nelem,1); dx = xx - xx'; dx = abs(dx);
yy = repmat(exyz(:,2)',nelem,1); dy = yy - yy'; dy = abs(dy);
%dist = sqrt( dx.^2 + dy.^2 ); 
%dist = dx + dy; 

% sinc covariance kernel:
%C = sinc(dist./(2*CorrL)).^2;
% or
% 0 ... exponential covariance kernel
% 1 ... Gaussian covariance kernel
% (0,1) ... finite Sobolev regularity of covariance kernel
delta = 0; 
% exponential or Gaussian covariance kernel:
%CorrL = 1/2*(CorrLx+CorrLy);
%C = exp(-(dist./CorrL).^(1+delta)); % * sig^2
C = exp( ( - dx./CorrLx - dy./CorrLy ).^(1+delta) ); % * sig^2

% compute KL modes
M = diag(eV);
%[phi,lambda] = eig(C);
[phi,lambda] = eig(M'*C*M,M);
lambda = diag(lambda);
[lambda,index] = sort(lambda,'descend');
if any(lambda) <= 0, error('The covariance matrix not SPD.'), end
if abs(sum(lambda)-sum(eV)) > 100*eps*nelem, error('Check scaling of eigenvalues!'), end
phi = phi(:,index);
gi = phi(:,1:N)*diag(sqrt(lambda(1:N)));

switch distribution
   case 'uniform'
      sig = Em*CoV;
      E = [Em*ones(nelem,1) gi*sig];
   case 'lognormal'
      % expansion of the lognormal field in terms of the Hermite polynomials
      E = PolynomialChaos.lognormalCoefficients(gi,Em,CoV,N,PK);
   otherwise
      error('What is the distribution?')
end

fprintf(' done.\n'), toc

return % end of function
