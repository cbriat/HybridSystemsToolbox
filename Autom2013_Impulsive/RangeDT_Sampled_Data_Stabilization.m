function [K,S,P,info] = RangeDT_Sampled_Data_Stabilization(A,B,T,d)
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
% [K,S,P,info] = RangeDT_Sampled_Data_Stabilization(A,B,T,d)
%
%  - T = [Tmin Tmax] is the range of dwell-time values
%  - d is the degree of polynomial variables
%  - K is the state-feedback gain ; i.e. u=K*x
%  - S is the clock-dependent matrix S(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*S(tau)*x
%  - P=S(0) is the matrix of the associated discrete-time Lyapunov
%    function Vd = x'*P*x for the discrete-time system x^+=expm(A*theta)*B,
%    Tmin <= theta <= Tmax
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

%% SYSTEM

n = size(A,1);
m = size(B,2);
na = n+m;

Tmin = T(1);
Tmax = T(2);

B0 = [zeros(n,m);
      eye(m)];
  
Abar = [A B;
        zeros(m,n+m)];   

J0 = blkdiag(eye(n),zeros(m,m));

%% SOS PROGRAM

eps = 1e-3; 
I = eye(na);

pvar x1 x2; % x1 = tau, x2 = theta
x = [x1, x2];
prog = sosprogram(x);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end

[prog, S] = sospolymatrixvar(prog,monomials(x1,0:d),[na,na],'symmetric');
[prog, G1] = sospolymatrixvar(prog,monomials(x1,0:dg),[na,na],'symmetric');
[prog, G2] = sospolymatrixvar(prog,monomials(x2,0:dg),[2*na,2*na],'symmetric');

[prog,Y] = sospolymatrixvar(prog,monomials(x,0),[1,na]);

S0 = subs(S,x1,0);
Stheta = subs(S,x1,x2);

gtau = x1*(Tmax-x1);
gtheta = (Tmax-x2)*(x2-Tmin);

prog = sosmatrixineq(prog,S0-eps*I,'quadraticMineq');

LMI1 = diff(S,x1)+Abar*S+S*Abar.'+eps*I; %% CT Condition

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

%% We extract solutions
S = sosgetsol(prog,S);
P = inv(double(sosgetsol(prog,S0)));
K =  double(sosgetsol(prog,Y))*P;

% disp(K)

return;
