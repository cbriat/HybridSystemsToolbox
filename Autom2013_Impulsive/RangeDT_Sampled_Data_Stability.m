function [S,P,info] = RangeDT_Sampled_Data_Stability(A,Ad,T,d)

% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust stability 
% analysis and stabilization of linear aperiodic impulsive and sampled-data
% systems under dwell-time constraints", Auomatica, 2013
%
%
% Solves the state-feedback stabilization problem under a range dwell-time 
% constraint for the (aperiodic) sampled-data system
%              dx/dt = A*x+Ad*ZOH(x)
%
% [prog,info] = RangeDT_Sampled_Data_Stability(A,Ad,T,d)
%
%  - T = [Tmin Tmax] is the range of dwell-time values
%  - d is the degree of polynomial variables
%  - S is the clock-dependent matrix S(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*S(tau)*x
%  - P=S(0) is the matrix of the associated discrete-time Lyapunov
%    function Vd = x'*P*x
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

%% SYSTEM

n = size(A,1);

[U,S,V] = svd(Ad);
m = rank(Ad);
Bd = U(:,1:m)*sqrtm(S(1:m,1:m));
Cd = sqrtm(S(1:m,1:m))*V(1:m,:);
na = n+m;

Tmin = T(1);
Tmax = T(2);
  
Abar = [A Bd;
        zeros(m,n+m)];   

J = [eye(n) zeros(n,m);
    Cd zeros(m,m)];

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
[prog, G2] = sospolymatrixvar(prog,monomials(x2,0:dg),[na,na],'symmetric');

S0 = subs(S,x1,0);
Stheta = subs(S,x1,x2);

gtau = x1*(Tmax-x1);
gtheta = (Tmax-x2)*(x2-Tmin);

prog = sosmatrixineq(prog,S0-eps*I,'quadraticMineq');

LMI1 = diff(S,x1)+Abar.'*S+S*Abar; %% CT Condition

LMI2 = J'*S0*J-Stheta+eps*I;

prog = sosmatrixineq(prog,G1,'quadraticMineq'); % Multipliers need to be SOS
prog = sosmatrixineq(prog,G2,'quadraticMineq');

prog = sosmatrixineq(prog,-LMI2-G2*gtheta,'quadraticMineq'); % DT Condition
prog = sosmatrixineq(prog,-LMI1-G1*gtau,'quadraticMineq');   % CT Condition
[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

S = sosgetsol(prog,S);
P = double(subs(S,x1,0));

return;
