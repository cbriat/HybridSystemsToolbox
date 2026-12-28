function [K,S,P,info] = RangeDT_Sampled_Data_MSStabilization(A,B,E1,E2,T,d,opt)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust stability 
% analysis and stabilization of linear aperiodic impulsive and sampled-data
% systems under dwell-time constraints", Auomatica, 2013
%
%
% Solves the state-feedback stabilization problem under a range dwell-time 
% constraint for the (aperiodic) sampled-data system
%              dx/dt = A*x+B*ZOH(u)
%
% [K,prog,info] = RangeDT_Sampled_Data_Stabilization(A,B,T,d)
%
%  - T = [Tmin Tmax] is the range of dwell-time values
%  - d is the degree of polynomial variables
%  - K is the state-feedback gain ; i.e. u=K*x
%  - prog is the SOS program
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

%% SYSTEM

if(nargin<6)
    error('Argument missing');
end

if(nargin==6)    
    if((size(A,1)~=size(A,2))||(isreal(A)~=1))
        error('The matrix A must be real square matrix');
    end
    
    if((size(E1,1)~=size(E1,2))||(isreal(E1)~=1))
        error('The matrix E1 must be real square matrix with the same dimension as A');
    end
    
    if((size(B,1)~=size(A,1))||(size(B,2)~=size(E2,2))||(isreal(B)~=1))
        error('The matrix B must be real and have the same number of rows as A and the same number of colums as E2');
    end
    
    if((size(E2,1)~=size(A,1))||(isreal(E2)~=1))
        error('The matrix E2 must be real and have the same number of rows as A');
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

n = size(A,1);
m = size(B,2);
na = n+m;

Tmin = T(1);
Tmax = T(2);

B0 = [zeros(n,m);
      eye(m)];
  
Abar = [A B;
        zeros(m,n+m)];   

E1bar = [E1 zeros(n,m);
         zeros(m,na)];
         
E2bar = [zeros(n,n) E2;
         zeros(m,na)];    
    
J0 = blkdiag(eye(n),zeros(m,m));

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
[prog, G1] = sospolymatrixvar(prog,monomials(x1,0:dg),[3*na,3*na],'symmetric');
[prog, G2] = sospolymatrixvar(prog,monomials(x2,0:dg),[2*na,2*na],'symmetric');

[prog,Y] = sospolymatrixvar(prog,monomials(x,0),[1,na]);

S0 = subs(S,x1,0);
Stheta = subs(S,x1,x2);

gtau = x1*(Tmax-x1);
gtheta = (Tmax-x2)*(x2-Tmin);

prog = sosmatrixineq(prog,S0-eps*I,'quadraticMineq');

LMI1 = [diff(S,x1)+Abar*S+S*Abar.' S*E1bar.' S*E2bar.';
        E1bar*S -S zeros(na,na);
        E2bar*S zeros(na,na) -S];  %% CT Condition

LMI2 = [-Stheta+eps*I J0*S0+B0*Y; %% DT Condition
    (J0*S0+B0*Y).' -S0];

prog = sosmatrixineq(prog,G1,'quadraticMineq'); % Multipliers need to be SOS
prog = sosmatrixineq(prog,G2,'quadraticMineq');

prog = sosmatrixineq(prog,-LMI1-G1*gtau,'quadraticMineq');   % CT Condition
prog = sosmatrixineq(prog,-LMI2-G2*gtheta,'quadraticMineq'); % DT Condition

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

%% We extract the solutions
P = inv(double(sosgetsol(prog,S0)));
S = sosgetsol(prog,S);
K = double(sosgetsol(prog,Y))*P;

return;
