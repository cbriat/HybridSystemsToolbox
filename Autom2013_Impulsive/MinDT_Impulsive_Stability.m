function [R,P,info] = MinDT_Impulsive_Stability(A,J,T,d,opt)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust stability 
% analysis and stabilization of linear aperiodic impulsive and sampled-data
% systems under dwell-time constraints", Auomatica, 2013
%
% Solves the stability ananalysis problem under a minimum dwell-time 
% constraint for the impulsive system
%              dx/dt = A*x
%                x^+ = J*x
%
% [Kc,Kd,prog,info] = MinDT_Impulsive_Stability(A,J,T,d)
%
%  - T is the minimum dwell-time value
%  - d is the degree of polynomial variables
%  - R is the clock-dependent matrix R(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*R(tau)*x
%  - P=R(T) is the matrix of the associated discrete-time Lyapunov
%    function Vd = x'*P*x
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

if(nargin<4)
    error('Argument missing');
end

if(nargin==4)
    if((size(A,1)~=size(A,2))||(isreal(A)~=1))
        error('The matrix A must be real square matrix');
    end
    if((size(J,1)~=size(J,2))||(isreal(J)~=1))
        error('The matrix J must be square');
    end
    if(T<=0)
        error('T must be a positive number')
    end
    if((round(d)~=d)||(d<=0))
        error('d must be a positive integer')
    end    
end

if(nargin==5)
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

%% Code start
n = size(A,1);
I = eye(n);

pvar tau
prog = sosprogram(tau);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end

[prog,R] = sospolymatrixvar(prog,monomials(tau,0:d),[n,n],'symmetric');
[prog, G1] = sospolymatrixvar(prog,monomials(tau,0:dg),[n n],'symmetric');
R0 = subs(R,tau,0);

RT = subs(R,tau,T);

prog = sosmatrixineq(prog,RT-eps*I,'quadraticMineq');

LMI1 = diff(R,tau)+A'*R+R*A+nsd*eps*eye(n);
LMI2 = J'*R0*J-RT+eps*I;
LMI3 = A'*RT+RT*A+eps*I;

prog = sosmatrixineq(prog,G1,'quadraticMineq');
prog = sosmatrixineq(prog,-LMI2,'quadraticMineq');
prog = sosmatrixineq(prog,-LMI1-G1*tau*(T-tau),'quadraticMineq');
prog = sosmatrixineq(prog,-LMI3,'quadraticMineq');

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

R = sosgetsol(prog,R);
P = double(subs(R,tau,T));

return

