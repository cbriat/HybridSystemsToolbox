function [S,P,info] = RangeDT_Impulsive_MSStability(A,Ec,J,Ed,T,d,opt)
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
%  - T = [Tmin Tmax] is the range of dwell-time values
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
    
    if((T(1)<=0)||(T(2)<=0)||(T(2)<T(1)))
        error('T(1) and T(2) must be positive real numbers satisfying 0 < T(1) <= T(2)');
    end
    
    if((round(d)~=d)||(d<=0))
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
Tmin = T(1);
Tmax = T(2);
I = eye(n);

pvar x1 x2; % x1 = tau, x2 = theta
x = [x1, x2];
prog = sosprogram(x);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end

[prog, S] = sospolymatrixvar(prog,monomials(x1,0:d),[n,n],'symmetric');
[prog, G1] = sospolymatrixvar(prog,monomials(x1,0:dg),[n,n],'symmetric');
[prog, G2] = sospolymatrixvar(prog,monomials(x2,0:dg),[n,n],'symmetric');

S0 = subs(S,x1,0);
Stheta = subs(S,x1,x2);

gtau = x1*(Tmax-x1);
gtheta = (Tmax-x2)*(x2-Tmin);

prog = sosmatrixineq(prog,S0-eps*I,'quadraticMineq');

LMI1 = diff(S,x1)+A.'*S+S*A+Ec'*S*Ec+eps*I; %% CT Condition
LMI2 = J'*S0*J-Stheta+Ed'*S0*Ed+eps*I;      %% DT Condition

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

return