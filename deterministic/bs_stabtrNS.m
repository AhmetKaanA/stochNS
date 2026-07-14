function [DT,U,Udot,time] = bs_stabtrNS(qmethod,time_dep,xy,ev,bound,A,B,C,G,AxB,...
                                uzero,dtzero,tfinal,tol,nstar,tout,max_n)
% BS_STABTRNS Adaptive stabilized trapezoidal rule for Navier-Stokes.
%
% Inputs:
%   qmethod   retained for the IFISS interface; this version uses navier_q2
%   time_dep  boundary mode passed to the boundary-condition helpers
%   xy, ev    mesh coordinates and Q2/Q1 element mapping
%   bound     boundary vertex indices
%   A, B, C   saddle-point matrices
%   G         velocity mass matrix
%   AxB       saddle-point solver function name
%   uzero     initial velocity
%   dtzero    initial time step
%   tfinal    final time or time barriers
%   tol       local time-step error tolerance
%   nstar     averaging frequency for solution smoothing
%   tout      output switch
%   max_n     maximum number of time steps
%
% Outputs:
%   DT        time-step history
%   U         velocity solution history
%   Udot      velocity time-derivative history
%   time      accepted solution times
%
% Based on IFISS STABTRNS
%
% modified by Bedrich Sousedik, March 2016.
% options clarifed by Ahmet Aydin, 2026

warning('on','MATLAB:nearlySingularMatrix'); wchar=27;
fprintf('Solving DAE system using stabilized TR ...\n')
AxBhandle = str2func(AxB);
[np,nuv] = size(B); nv=nuv/2;
ub = uzero; 
Ndof = length(ub); 
T = tfinal; 
dt0 = dtzero;

% Preallocate in chunks; arrays grow below if more steps are accepted.
DT = zeros(1,100); U = zeros(Ndof,100); time = zeros(1,100);
Udot = zeros(Ndof,100);
f = zeros(nuv,1); gzero = zeros(np,1);

% Initialize with the boundary-corrected linearized system.
[fst,gst] = bs_unsteadyflowbc(time_dep,A+(1/dt0)*G,B,f,gzero,xy,bound,dtzero);

bdy = fst(bound);
if tout == 1,
   fprintf('\n  initial nonlinear residual is %e \n',norm([fst;gst]))
   fprintf('             boundary change is %e \n',norm(bdy)), 
end

N = navier_q2(xy,ev,ub,1);
Anst = A + [N, sparse(nv,nv); sparse(nv,nv), N];

[Gst,Bst,fzz,gzz] = bs_dtflowbc(time_dep,G,B,-Anst*ub,gzero,xy,bound,0,dt0);
xpot = [Gst,Bst';Bst,-C]\[fzz;gzz];
udotb = xpot(1:nuv); 
pdotb = xpot(nuv+1:end); 

% Enforce compatibility of the initial velocity with the divergence constraint.
divres_norm = norm(gzero-Bst*ub,inf);
if divres_norm > 10*eps,
   fprintf('initial divergence residual is %e',divres_norm)
   error('incompatible  initial data!')
end

% Report singularity warnings once, then suppress repeated messages.
[lastmsg, msgid] = lastwarn; 
if length(msgid) == wchar,
   lastmsg, 
   fprintf('This should not cause difficulty for enclosed flow problems.\n');
end
warning('off','MATLAB:nearlySingularMatrix'); 

if tout == 1,
   fprintf('\n   step  timestep       time        divresidual '), 
end

%%% First time step
n = 1;                                              % time step index 
ww = ub + dt0*udotb;                                % w(dt0)
N = navier_q2(xy,ev,ww,0);
Anst = 2*G + dt0*A + dt0*[N, sparse(nv,nv); sparse(nv,nv), N];
fnst = G*udotb - (A + [N, sparse(nv,nv); sparse(nv,nv), N])*ub;
gnst = -(B*ub);
[Anst,Bst,fzz,gzz] = bs_dtflowbc(time_dep,Anst,B,fnst,(1/dt0)*gnst,xy,bound,0,dt0);

% Solve for the first trapezoidal velocity update.
[v,pns] = AxBhandle(Anst,Bst,C,fzz,gzz,1);

xns = [v;pns];
u = ub + dt0*v;          % u(dt0)
udot = 2*v - udotb;      % du/dt(dt0)
udd = (udot-udotb)/dt0;  % second derivative
dt = dt0;    t = dt;
n=2;
DT(1:2) = [dt0, dt0];
U(:,1) = ww; U(:,2) = u;
Udot(:,1) = udotb; Udot(:,2) = udot;
time(1:2) = [0,dt0];

% Adaptive time stepping until the final barrier is reached.
flag = 0; nrej = 0; avflag = 0;  nav = nstar; tstar = tfinal(end);
barrier = 1; nbarrier=length(T);
while t <= T(end) && flag == 0

   % Shorten dt when the next step would pass a requested output barrier.
   if t+dt > T(barrier)
      dt = T(barrier)-t;
      if barrier == nbarrier
         flag = 1;
      end
   end

   if n == max_n, flag = 1; fprintf('\nToo slow -- step limit reached!'), end

   % Predictor state used to assemble the nonlinear convection matrix.
   ww = (1+(dt/dt0))*u - (dt/dt0)*ub;
   N = navier_q2(xy,ev,ww,0);

   Anst = 2*G + dt*A + dt*[N, sparse(nv,nv); sparse(nv,nv), N];
   fnst = G*udot -(A + [N, sparse(nv,nv); sparse(nv,nv), N])*u;

   gnst= -(B*u);
   [Anst,Bst,fzz,gzz] = bs_dtflowbc(time_dep,Anst,B,fnst,(1/dt)*gnst,xy,bound,t,t+dt);

   % Solve the current trapezoidal step.
   [v,pns] = AxBhandle(Anst,Bst,C,fzz,gzz,n);

   xns = [v;pns];
   w = udot + (.5*dt)*udd;
   udiff = v - w;
   uAB2  = u + dt*w;
   upTR  = u + dt*v;
   % Local truncation error estimate.
   d = (dt^2/(3*(dt+dt0)))*sqrt((udiff'*(G*udiff)));
   if tout == 1,
      fprintf('\n  %4i   %9.3e   %11.3e    %9.3e   ', n, dt, t+dt,norm(gnst)); 
   end
   % Accept or reject the step using the local truncation error estimate.
   if d < ((1/0.7)^3)*tol % accepted ste
      if (t>tstar && avflag==0) || ~rem(n,nav)    % smooth by averaging
         ub  = .5*(u+ub);
         ub  = bs_resetflowbc(time_dep,ub,xy,bound,t-.5*dt0); % reset boundary values
         udotb = .5*(udot+udotb);
         dt0 = .5*(dt+dt0);                     % correct the old timestep
         u = .5*(u + upTR);
         udot = v;
	      t = t + .5*dt;                          % leave dt unchanged
         u  = bs_resetflowbc(time_dep,u,xy,bound,t);         % reset boundary values
         avflag=1;
         if nav == 1e4, nav = n; end
         if tout == 1, fprintf('--- Averaging'), end
      else % regular step
         dt0 = dt;
         t = t+dt0;
         ub = u;
         u = upTR;
         udotb = udot;
         udot = 2*v - udot; 
      end
      udd = (udot-udotb)/dt0;
      n = n+1;

      % Grow storage when the accepted-step history exceeds the current chunk.
      if n > length(time)
         DT   = [DT   zeros(1,100)];
         U    = [U zeros(Ndof,100)];
         Udot = [Udot zeros(Ndof,100)];
         time = [time zeros(1,100)];
      end
      DT(n) = dt;
      U(:,n) = u;
      time(n) = t;
      Udot(:,n) = udot;
   else
      % Rejected step.
      nrej = nrej + 1;
      if tout == 1,
         fprintf(' oops .. step was rejected'), 
      end
   end
  
   % Advance to the next requested barrier after accepting enough time.
   if barrier < nbarrier
      if t >= T(barrier)
         barrier = barrier + 1;
      end
   end
   
   % Compute the next time step.
   dt = dt*(tol/d)^(1/3);
end % end of timestep loop


% Trim unused preallocated columns.
fprintf('\nfinished in %4i steps!\n',n)
DT = DT(1:n);
U = U(:,1:n);
Udot = Udot(:,1:n);
time = time(1:n);
if nrej > 0,
   disp([int2str(nrej),' rejections in total: tol = ',num2str(tol)]), 
end

return % end of function
