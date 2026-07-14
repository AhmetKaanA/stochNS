function [A,B,Q,G,Bx,By,f,g,x,y,xy,xyp,mp,map,ee] = sfemMatrices(qmethod,x,y,xy,mv,bound,...
    viscosity0,distribution,KL,PK,CoV,relCorrLx,relCorrLy)
%
%
% ----------------------------------------------------------------------
% based on IFISS 3.2/3.4, by Bedrich Sousedik, February 2016.


%q_in = 3; ~ Q2-Q1 elements

% initialize (for output of  this function)
mp=[];map=[];ee=[];

% create grid
%   input
%          x          x coordinate vector
%          y          y coordinate vector 
%          xy         Q2 nodal coordinate vector  
%          mv         Q2 macroelement mapping matrix
%          bound      boundary vertex vector
%   output
%          xyp        Q1 nodal (aka vertex) coordinate vector
%          mp         Q1 element mapping matrix
%          map        Q2->Q1 vertex mapping vector
%          ee         element edge connection matrix
switch qmethod
   case 2
      [x,y,xy,xyp,mp,map] = q2q1gridx(x,y,xy,mv,bound);
   case 3
      [x,y,xy,xyp,ee] = q2p1grid(x,y,xy,mv,bound);
end

if KL > 0
   CorrLx = relCorrLx * abs(max(x)-min(x)); % *size of the domain in x dir.
   CorrLy = relCorrLy * abs(max(y)-min(y)); % *size of the domain in y dir.
   viscosity = solve_covariance(xy,mv,viscosity0,distribution,KL,PK,CoV,CorrLx,CorrLy);
else % deterministic (mean problem)
   viscosity = viscosity0*ones(size(mv,1),1);
end

% compute PCE of 'stiffness' matrix (matrices)
%   input
%          xy         Q2 nodal coordinate vector 
%          xyp        Q1 nodal (aka vertex) coordinate vector  
%          mv         Q2 element mapping matrix
%          mp         Q1 element mapping matrix
%   output
%          A          Q2 vector diffusion matrix
%          B          Q2-Q1 divergence matrix 
%          Q          Q1 mass matrix 
%          G          Q2 vector mass matrix 
%          Bx         Q2 x-derivative matrix    
%          By         Q2 y-derivative matrix    
%          f          velocity rhs vector
%          g          pressure rhs vector
switch qmethod
   case 2
%       [A,B,Q,G,Bx,By,f,g] = stokes_q2q1(xy,xyp,mv,mp);
      [A,B,Q,G,Bx,By,f,g] = sfemStokes_q2q1(viscosity,xy,xyp,mv,mp);
   case 3
%       [A,B,Q,G,Bx,By,f,g] = stokes_q2p1(xy,xyp,mv);
      [A,B,Q,G,Bx,By,f,g] = sfemStokes_q2p1(viscosity,xy,xyp,mv);
end

% gohome
% cd datafiles 
% save obstacle_stokes_nobc.mat pde domain qmethod  A B Q f g xy xyp mbound bound x y 
% save obstacle_stokes_nobc.mat pde domain Bx By bndxy bnde obs -append
% 
% save obstacle_stokes_nobc.mat G mv mp map -append

return % end of function