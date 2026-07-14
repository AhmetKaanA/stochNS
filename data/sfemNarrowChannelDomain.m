function [mv,xy,x,y,bndxy,bnde,narrowing,bound,mbound] = sfemNarrowChannelDomain(nc,grid_type,b_out)
% 
% 
% Output:
% mv ... q2 element mapping matrix (local to global node map)
% xy ... coordinate vector (nodal x, y coordinates)
% x,y ... (unique) list of coordinates on the grid in x,y direction
% bound ... Dirichlet boundary vertices
% mbound ... Dirichlet boundary elements
% Problem specific user input:
% bndxy: vertices that define the domain and obstacle(s) 
%        (x-coordinate y-coordinate)
% bnde: boundary edges 
%      (node1 node2 1(for dirichlet)/0(for neumann))
% obs: obstacles 
%      (node1 node2 node3 node4)
% sbnde: boundary edges near which stretching is needed 
%       (edge1 edge2 ...)
% 'obs' and/or 'sbnde' can be absent if there is no obstacle in the problem
% and/or only uniform grid is needed
% ----------------------------------------------------------------------
% based on IFISS 3.2, by Bedrich Sousedik, February 2016.


fprintf('\n\nGrid generation for Narrow Channel domain.\n')

if nc < 3
   error('illegal parameter choice, try again.')
% elseif nc == 3
%    fprintf('**** Warning: increasing obstacle size for nc=3 ****\n');
end

n = 2^nc;
xy = []; mv = [];

% compute mesh size h and uniform x, y coordinate (problem nonspecific)

if nc == 3
   error('nc=3: grid too small')
   b_in = 0; %b_out = 12;
   g_in = 1.5; g_out = 2.5; %g_y = 0.70;
else
   b_in = 0; %b_out = 12;
   g_in = 1.75; g_out = 3.00; %g_y = 0.80;
end   

h = min(b_out-b_in,1-(-1))/n;
x = [b_in:h:b_out]';
y = [-1:h:1]';

if nc < 6
   g_y = -1 + 3*(4*h*(nc-3));   % abs of y coordinate of the groove
elseif nc == 6
   g_y = -1 + 3*(4*h*(nc-2));   % abs of y coordinate of the groove
else
   error('nc>=7: grid too large')
end

bndxy = [ b_in    -1.0000
          g_in    -1.0000 
          g_in     -g_y
         g_out     -g_y
         g_out   -1.0000
         b_out   -1.0000
         b_out    1.0000
         g_out    1.0000
         g_out      g_y
         g_in       g_y
         g_in     1.0000
         b_in     1.0000   ];

bnde = ...
   [ 1     2     1  
     2     3     1
     3     4     1
     4     5     1
     5     6     1
     6     7     0
     7     8     1
     8     9     1
     9    10     1
    10    11     1
    11    12     1 
    12     1     1 ];
%  obs = [5 6 7 8];
narrowing = [2 3 4 8 9 10];
sbnde = [2 3 4 8 9 10];%5 6 7 8];

% generate xy coordinates and element mapping matrix (problem specific)

% [xyi,mvi] = rec_domain_q2(x1,x2,y1,y2,h,xy)

% [xy1,mv1] = rec_domain_q2(0,bndxy(obs(1),1),-1,1,h,xy);
% [xy1,mv1] = rec_domain_q2_refined(0,bndxy(obs(1),1),-1,1,h,xy);
[xy1,mv1] = rec_domain_q2(0,g_in,-1,1,h,xy);
xy = [xy;xy1];
mv = [mv;mv1];

% [xy2,mv2] = rec_domain_q2(bndxy(obs(1),1),bndxy(obs(2),1),-1,bndxy(obs(1),2),h,xy);
[xy2,mv2] = rec_domain_q2(g_in,g_out,-g_y,g_y,h,xy);
xy = [xy;xy2];
mv = [mv;mv2];

% [xy3,mv3] = rec_domain_q2(bndxy(obs(1),1),bndxy(obs(2),1),bndxy(obs(3),2),1,h,xy);
[xy3,mv3] = rec_domain_q2(g_out,b_out,-1,1,h,xy);
xy = [xy;xy3];
mv = [mv;mv3];

% compute boundary vertices and edges (problem nonspecific)

[bound,mbound] = bs_findboundary(bndxy,bnde,xy,mv);

% compute stretched grid (problem nonspecific)
if grid_type == 2
   [xs,ys,xys] = stretch_grid(x,y,xy,bndxy,bnde,sbnde,h);
   x = xs; 
   y = ys; 
   xy = xys;
end

return % end of function


% old: from obstacle:

n = 2^nc;
xy = []; mv = [];

if nc == 3
    bndxy = ...
           [ 0   -1.0000
        b_out   -1.0000
        b_out    1.0000
             0    1.0000
        1.5000   -0.5000
        2.5000   -0.5000
        2.5000    0.5000
        1.5000    0.5000];
else
    bndxy = ...
           [ 0   -1.0000
        b_out   -1.0000
        b_out    1.0000
             0    1.0000
        1.7500   -0.2500
        2.2500   -0.2500
        2.2500    0.2500
        1.7500    0.2500];
end

bnde = ...
   [ 1     2     1
     2     3     0
     3     4     1
     4     1     1
     5     6     1
     6     7     1
     7     8     1
     8     5     1 ];
 obs = [5 6 7 8];
 sbnde = [5 6 7 8];

% compute mesh size h and uniform x, y coordinate (problem nonspecific)

h = min(max(bndxy(:,2)) - min(bndxy(:,2)),max(bndxy(:,1)) - min(bndxy(:,1)))/n;
x = [min(bndxy(:,1)):h:max(bndxy(:,1))]';
y = [min(bndxy(:,2)):h:max(bndxy(:,2))]';

% generate xy coordinates and element mapping matrix (problem specific)

% [xyi,mvi] = rec_domain_q2(x1,x2,y1,y2,h,xy)

%[xy1,mv1] = rec_domain_q2(0,bndxy(obs(1),1),-1,1,h,xy);
[xy1,mv1] = rec_domain_q2_refined(0,bndxy(obs(1),1),-1,1,h,xy);
xy = [xy;xy1];
mv = [mv;mv1];

[xy2,mv2] = rec_domain_q2(bndxy(obs(1),1),bndxy(obs(2),1),-1,bndxy(obs(1),2),h,xy);
xy = [xy;xy2];
mv = [mv;mv2];

[xy3,mv3] = rec_domain_q2(bndxy(obs(1),1),bndxy(obs(2),1),bndxy(obs(3),2),1,h,xy);
xy = [xy;xy3];
mv = [mv;mv3];

[xy4,mv4] = rec_domain_q2(bndxy(obs(2),1),b_out,-1,1,h,xy);
xy = [xy;xy4];
mv = [mv;mv4];

% compute boundary vertices and edges (problem nonspecific)

[bound,mbound] = bs_findboundary(bndxy,bnde,xy,mv);

% added by Bedrich Sousedik:
% x=unique(xy(:,1)); y=unique(xy(:,2));

% compute stretched grid (problem nonspecific)
if grid_type == 2
   [xs,ys,xys] = stretch_grid(x,y,xy,bndxy,bnde,sbnde,h);
   x = xs; 
   y = ys; 
   xy = xys;
%    % added by Bedrich Sousedik:
%    x=unique(xy(:,1)); y=unique(xy(:,2));
end

% % % re-stretch grid (by Bedrich Sousedik, January 2016)
% x1 = unique(xy(:,1));
% [x,xy] = restretch_grid(x1,xy);

% %% save grid file (only file name is problem specific)
% gohome 
% cd datafiles
% save obstacle_grid.mat mv xy bound mbound x y ...
%         bndxy bnde obs %stretch

return % end of function