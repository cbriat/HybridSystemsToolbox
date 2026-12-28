function [R,P,info] = MinDT_Impulsive_MSStability(A,Ec,J,Ed,T,d,opt)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust stability 
% analysis and stabilization of linear aperiodic impulsive and sampled-data
% systems under dwell-time constraints", Auomatica, 2016
%
% Solves the stability ananalysis problem under a minimum dwell-time 
% constraint for the stochastic impulsive system
%              dx = A*x*dt+Ec*x*dW
%                x^+ = J*x+Ed*x*v
%
% [Kc,Kd,prog,info] = MinDT_Impulsive_MSStability(A,Ec,J,Ed,T,d)
%
%  - T is the minimum dwell-time value
%  - d is the degree of polynomial variables
%  - prog is the SOS program
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates


if(nargin<6)
    error('Argument missing');
end
if(nargin==6)
    if((size(A,1)~=size(A,2))||(isreal(A)~=1))
        error('The matrix A must be real square matrix');
    end
    
    if((size(Ec,1)~=size(Ec,2))||(isreal(Ec)~=1))
        error('The matrix Ec must be real square matrix');
    end
    
    if((size(J,1)~=size(J,2))||(isreal(J)~=1))
        error('The matrix J must be square');
    end
    
    if((size(Ed,1)~=size(Ed,2))||(isreal(Ed)~=1))
        error('The matrix Ed must be real square matrix');
    end
    
    if(T<=0)
        error('T must be a positive number');
    end
    
    if(round(d)~=d)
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

LMI1 = diff(R,tau)+A'*R+R*A+Ec'*R*Ec+eps*I;
LMI2 = J'*R0*J-RT+Ed'*R0*Ed+eps*I;
LMI3 = A'*RT+RT*A+Ec'*RT*Ec+eps*I;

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

