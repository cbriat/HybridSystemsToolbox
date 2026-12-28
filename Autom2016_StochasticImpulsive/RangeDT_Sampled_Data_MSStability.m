function [S,P,info] = RangeDT_Sampled_Data_MSStability(A,Ad,E1,E2,T,d,opt)

% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Stability analysis and stabilization of
% stochastic linear impulsive, switched and sampled-data systems under
% dwell-time constraints", Auomatica, 2016
%
%
% Solves the state-feedback stabilization problem under a range dwell-time 
% constraint for the (aperiodic) sampled-data system
%              dx = A*x*dt+E1*x*dW1+Ad*ZOH(x)*dt+E2*ZOH(x)*dW2
%
%   [S,P,info] = RangeDT_Sampled_Data_Stability(A,Ad,T,d)
%
%   - T = [Tmin Tmax] is the range of dwell-time values
%   - d is the degree of polynomial variables
%   - S is the solution of the LMI constraint
%   - P = inv(S(0)) is the matrix of the discrete-time Lyapunov function
%   - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates and the number of variables in
%    the SDP problem

%% SYSTEM

n = size(A,1);

if(nargin<6)
    error('Argument missing');
end

if(nargin==6)
    if((size(A,1)~=size(A,2))||(isreal(A)~=1))
        error('The matrix A must be real square matrix');
    end
    
    if((size(E1,1)~=size(E1,2))||(isreal(E1)~=1))
        error('The matrix E1 must be real square matrix');
    end
    
    if((size(Ad,1)~=size(Ad,2))||(isreal(Ad)~=1))
        error('The matrix Ad must be square');
    end
    
    if((size(E2,1)~=size(E2,2))||(isreal(E2)~=1))
        error('The matrix E2 must be real square matrix');
    end
    
    if((T(1)<=0)||(T(2)<=0)||(T(2)<T(1)))
        error('T(1) and T(2) must be positive real numbers satisfying 0 < T(1) <= T(2)');
        
    end
    
    if((round(d)~=d)||d<=0)
        error('d must be a positive integer')
    end
end

if(nargin==7)
    if(isfield(opt,'eps')==0)
        eps = 1e-3; % Threshold. Choosing this to be too small may result in incorrect results.
    else
        eps = opt.eps;
    end
    %
    if(isfield(opt,'nsd')==0)
        nsd = 1; % Threshold. Choosing this to be too small may result in incorrect results.
    else
        nsd = 0;
    end
else % Default
    eps = 1e-3;
    nsd = 1;
    solver = 'SeDuMi';
    solver_param = 2;
    method = 'SOS';
end
    
% [U,S,V] = svd(Ad);
% m = rank(Ad);
% Bd = U(:,1:m)*sqrtm(S(1:m,1:m));
% Cd = sqrtm(S(1:m,1:m))*V(1:m,:);
% na = n+m;
na = 2*n;

Tmin = T(1);
Tmax = T(2);
  
Abar = [A Ad;
        zeros(n,na)];

E1bar = [E1 zeros(n,n);
         zeros(n,na)];
         
E2bar = [zeros(n,n) E2;
         zeros(n,na)];
     
Jbar = [eye(n) zeros(n,n);
        eye(n) zeros(n,n)];

%% SOS PROGRAM

eps = 1e-3;
I = eye(na);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end

pvar x1 x2; % x1 = tau, x2 = theta
x = [x1, x2];
prog = sosprogram(x);
[prog, S] = sospolymatrixvar(prog,monomials(x1,0:d),[na,na],'symmetric');
[prog, G1] = sospolymatrixvar(prog,monomials(x1,0:dg),[na,na],'symmetric');
[prog, G2] = sospolymatrixvar(prog,monomials(x2,0:dg),[na,na],'symmetric');

S0 = subs(S,x1,0);
Stheta = subs(S,x1,x2);

gtau = x1*(Tmax-x1);
gtheta = (Tmax-x2)*(x2-Tmin);

prog = sosmatrixineq(prog,S0-eps*I,'quadraticMineq');

LMI1 = diff(S,x1)+Abar.'*S+S*Abar+E1bar.'*S*E1bar+E2bar.'*S*E2bar; %% CT Condition

LMI2 = Jbar'*S0*Jbar-Stheta+eps*I;

prog = sosmatrixineq(prog,G1,'quadraticMineq'); % Multipliers need to be SOS
prog = sosmatrixineq(prog,G2,'quadraticMineq');

prog = sosmatrixineq(prog,-LMI1-G1*gtau,'quadraticMineq');   % CT Condition
prog = sosmatrixineq(prog,-LMI2-G2*gtheta,'quadraticMineq'); % DT Condition

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

P = double(sosgetsol(prog,S0));
S = sosgetsol(prog,S);

return;
