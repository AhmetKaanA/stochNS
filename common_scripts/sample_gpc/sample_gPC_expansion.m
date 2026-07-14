function y = sample_gPC_expansion(normalize_cijk,u,MC,N,NP,sXi,gPCtype)
% function y = sample_gPC_expansion(normalize_cijk,u,MC,N,NP,sXi,gPCtype)
% Sample a gPC chaos expansion from its (given) coefficients.
% ----------------------------------------------------------------------
% by Bedrich Sousedik, November 2013.


y = zeros(1,MC);
for m1=1:NP
    %m1
    MultiIndex=PolynomialChaos.multiIndex(m1-1,N);
    PolyValue = ones(1,MC);
    for m2=1:N
        polynomial = PolynomialChaos.polynomialCoefficients( ...
            normalize_cijk, MultiIndex(m2), gPCtype);
        PolyValue=PolyValue.*polyval(polynomial,sXi(m2,:));
    end    
    y=y+u(m1).*PolyValue;
end

return % end of functions
