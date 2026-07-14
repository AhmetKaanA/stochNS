function sPsi = sample_Psi(normalize_cijk,N,NP,NPK,MC,sXi,gPCtype)
% function sPsi = sample_Psi(normalize_cijk,N,NP,NPK,MC,sXi,gPCtype)
% Sample the gPC basis using supplied samples of random variables. 
% ----------------------------------------------------------------------
% by Bedrich Sousedik, October 2013.

sPsi = ones(max(NP,NPK),MC);
for m1 = 1:max(NP,NPK)
   %sPsi(m1,:) = polyval(Psi{m1},sXi);
   MultiIndex = PolynomialChaos.multiIndex(m1-1,N); % start with Psi_0 (=1)
   for m2=1:N
      polynomial = PolynomialChaos.polynomialCoefficients( ...
          normalize_cijk, MultiIndex(m2), gPCtype);
      sPsi(m1,:) = sPsi(m1,:).*polyval(polynomial,sXi(m2,:));
   end
end

return % end of function
