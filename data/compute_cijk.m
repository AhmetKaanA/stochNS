function cijk = compute_cijk(normalize_cijk,N,NP,NPK,gPCtype)
% function cijk = compute_cijk(normalize_cijk,N,NP,NPK,gPCtype)
% Compute the tensor cijk.
% ----------------------------------------------------------------------
% Bedrich Sousedik, June 2014.


fprintf('\nComputing the cijk ... '),tic
% note: the coefficient expansion for K is here in the 3rd, not 1st, slot!
cijk = zeros(NP,NP,max(NP,NPK));
for i = 0:NP-1
   for j = 0:NP-1
      % for gPC expansion set k=0:NP-1, for KL set k=0:N (stoch. dim.)
      for k = 0:max(NP,NPK)-1
         cijk(i+1,j+1,k+1) = ...
             PolynomialChaos.basisProduct(normalize_cijk,[i j k],N,gPCtype);
      end
   end
end
fprintf('\n... done in %d seconds.\n',toc)

[i,j,k] = size(cijk);
ecijk = nonzeros(unique(cijk));
fprintf('The size of cijk is %ix%ix%i and there are %i nonzeros.\n',i,j,k,nnz(cijk));
fprintf('The nonzero values of cijk are in [%d,%d].\n',min(ecijk),max(ecijk));

return % end of function
