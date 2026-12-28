function [S,P,info] = RangeDT_Impulsive_Stability(A,J,T,d,opt)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust stability 
% analysis and stabilization of linear aperiodic impulsive and sampled-data
% systems under dwell-time constraints", Auomatica, 2013
%
%
% Solves the stability ananalysis problem undera range dwell-time
% constraint for the impulsive system
%              dx/dt = A*x
%                x^+ = J*x
%
% [Kc,Kd,prog,info] = RangeDT_Impulsive_Stability(A,J,T,d)
%
%  - T = [Tmin Tmax] is the range of dwell-time values
%  - d is the degree of polynomial variables
%  - S is the clock-dependent matrix S(tau) of the clock-dependent
%    quadratic Lyapunov function V=x'*S(tau)*x
%  - P=S(0) is the matrix of the associated discrete-time Lyapunov
%    function Vd = z'*P*z for the system z^+=expm(A*theta)*J*z for all
%    T(1) <= theta <= T(2)
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates and the number of primal and dual
%    variables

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
    if((T(1)<=0)||(T(2)<=0)||(T(2)<T(1)))
        error('T(1) and T(2) must be positive real numbers satisfying eps < T(1) <= T(2)');
        
    end
    if((round(d)~=d)||d<=0)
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

% eps = 0.01;

n = size(A,1);
Tmin = T(1);
Tmax = T(2);

%% SOS PROGRAM

eps = 1e-3; 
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

gtau = x1*(Tmax-x1);


prog = sosmatrixineq(prog,S0-eps*I,'quadraticMineq');

LMI1 = diff(S,x1)+A.'*S+S*A+eps*I; %% CT Condition

prog = sosmatrixineq(prog,G1,'quadraticMineq'); % Multipliers need to be SOS
prog = sosmatrixineq(prog,G2,'quadraticMineq');

prog = sosmatrixineq(prog,-LMI1-G1*gtau,'quadraticMineq');   % CT Condition

if(Tmin==Tmax)
    ST = subs(S,x1,Tmin);
    LMI2 = -ST+J'*S0*J+eps*I;
    prog = sosmatrixineq(prog,-LMI2,'quadraticMineq'); % DT Condition    
else
    Stheta = subs(S,x1,x2);
    gtheta = (Tmax-x2)*(x2-Tmin);
    LMI2 = -Stheta+J'*S0*J+eps*I;
    prog = sosmatrixineq(prog,-LMI2-G2*gtheta,'quadraticMineq'); % DT Condition
end

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

P = double(sosgetsol(prog,S0));
S = sosgetsol(prog,S);

return