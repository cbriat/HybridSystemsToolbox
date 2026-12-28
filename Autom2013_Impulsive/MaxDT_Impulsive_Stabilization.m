function [Kc,Kd,R,P,info] = MaxDT_Impulsive_Stabilization(A,Bc,J,Bd,T,d,opt)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust stability 
% analysis and stabilization of linear aperiodic impulsive and sampled-data
% systems under dwell-time constraints", Auomatica, 2013
%
%
% Solves the state-feedback stabilization problem under a minimum dwell-time
% dwell-time constraint for the system
%              dx/dt = A*x+Bc*ux
%                x^+ = J*x+Bd*ud
%
% [Kc,Kd,prog,info] = MaxDT_Impulsive_Stabilization(A,Bc,J,Bd,T,d)
%
%  - T is the maximum dwell-time value
%  - d is the degree of polynomial variables
%  - Kc is the continuous-time gain; i.e. uc=Kc*x
%  - Kd is the discrete-time gain; i.e. ud=Kd*x
%  - R is the clock-dependent matrix R(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*R(tau)*x
%  - P=inv(R(T)) is the matrix of the associated discrete-time Lyapunov
%    function Vd = x'*P*x
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

n = size(A,1);
mc = size(Bc,2);
md = size(Bd,2);



if(nargin==7)
    if(isfield(opt,'eps')==0)
        eps = 1e-3; % Threshold. Choosing this to be smaller may result in incorrect results.
    else
        eps = opt.eps;
    end
    %
    if(isfield(opt,'nsd')==0)
        nsd = 1; % 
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

% Code starts
I = eye(n);

pvar tau
prog = sosprogram(tau);
Zd = monomials(tau,0:d);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end
Zgd = monomials(tau,0:dg);

[prog,R] = sospolymatrixvar(prog,Zd,[n,n],'symmetric');
[prog, G1] = sospolymatrixvar(prog,Zgd,[n n],'symmetric');

[prog, Yc] = sospolymatrixvar(prog,Zd,[mc n]);
[prog, Yd] = sospolymatrixvar(prog,1,[md n]);

R0 = subs(R,tau,0);
RT = subs(R,tau,T);

prog = sosmatrixineq(prog,RT-eps*I,'quadraticMineq');
prog = sosmatrixineq(prog,R0-eps*I,'quadraticMineq');

LMI1 = -diff(R,tau)+A*R+R*A'+Bc*Yc+Yc.'*Bc'+eps*I;

LMI2 = [-R0+eps*I J*RT+Bd*Yd;
        (J*RT+Bd*Yd).' -RT];
    
YcT = subs(Yc,tau,T);
LMI3 = A*RT+RT*A'+Bc*YcT+(Bc*YcT).'-eps*I;

prog = sosmatrixineq(prog,G1,'quadraticMineq');
prog = sosmatrixineq(prog,-LMI2,'quadraticMineq');
prog = sosmatrixineq(prog,-LMI1-G1*tau*(T-tau),'quadraticMineq');
prog = sosmatrixineq(prog,LMI3,'quadraticMineq');

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

Rt = sosgetsol(prog,R);
clear R
R = p2s(Rt);

P = inv(double(subs(R,'tau',T)));
Kc = p2s(sosgetsol(prog,Yc))*inv(R);
Kd = double(sosgetsol(prog,Yd)*P);


return

