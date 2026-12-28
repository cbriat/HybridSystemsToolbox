function [Kc,Kd,S,P,info] = MinDT_Impulsive_MSStabilization(A,Ec,Bc1,Bc2,J,Ed,Bd1,Bd2,T,d,ops)
% Copyright (C)2017 Corentin Briat
% Code associated with the paper "Convex conditions for robust stability 
% analysis and stabilization of linear aperiodic impulsive and sampled-data
% systems under dwell-time constraints", Auomatica, 2013
%
%
% Solves the state-feedback stabilization problem under a minimum dwell-time
% dwell-time constraint for the system
%              dx = (A*x+Bc1*uc)*dt+(Ec*x+Bc2*uc)*dW
%             x^+ = (J*x+Bd1*ud)+(Ed*x+Bd2*ud)*nu
%
% [Kc,Kd,S,Pinfo] = MinDT_Impulsive_Stabilization(A,Bc,J,Bd,T,d)
%
%  - T is the minimum dwell-time value
%  - d is the degree of polynomial variables
%  - Kc is the continuous-time gain; i.e. ux = Kc*x
%  - Kd is the discrete-time gain; i.e. ud = Kd*x
%  - S is the solution to the stability conditions characterized by the
%  negative semidefiniteness of the matrices:
%
%       [dS/dtau+A*S+S+A'*Bc1*Yc+Yc'*Bc1'   Ec*S+Bc2*Yc]
%                (Ec*S+Bc2*Yc)'                 -S     ]
%
%       [A*S(T)+S(T)*A'+Bc1*Yc(T)+Yc(T)'*Bc1'   Ec*S(T)+Bc2*Yc(T)]
%            (Ec*S(T)+Bc2*Yc(T))'                    -S(T)       ]
%
%       [   -S0+eps*I       J*ST+Bd1*Yd    Ed*ST+Bd2*Yd]
%       | (J*ST+Bd1*Yd)'        -ST             0      |
%       [ (Ed*ST+Bd2*Yd)'        0             -ST     ]
%
%  - P = inv(S(T)) is the matrix of the discrete-time quadratic Lyapunov
%  function
%  - info contains various information about the outcome of the solvers
%    such as (in)feasibility certificates

 
if(nargin<10)
    error('Argument missing');
end

if(nargin==10)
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
        error('T must be a positive number')
    end
    
    if((round(d)~=d)||(d<=0))
        error('d must be a positive integer')
    end
end

if(nargin==11)
        if(isfield(opt,'eps')==0)
        eps = 1e-3; % Threshold. Choosing this to be too small may result in incorrect results.
    else
        eps = opt.eps;
    end
    %
    if(isfield(opt,'nsd')==0)
        nsd = 1;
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
mc = size(Bc1,2);
md = size(Bd1,2);
I = eye(n);

pvar tau
prog = sosprogram(tau);

if(mod(d,2)==0)
    dg = d;
else
    dg = d+1;
end

[prog,S] = sospolymatrixvar(prog,monomials(tau,0:d),[n,n],'symmetric');
[prog, G1] = sospolymatrixvar(prog,monomials(tau,0:dg),[2*n 2*n],'symmetric');

[prog, Yc] = sospolymatrixvar(prog,monomials(tau,0:d),[mc n]);
[prog, Yd] = sospolymatrixvar(prog,1,[md n]);

S0 = subs(S,tau,0);
ST = subs(S,tau,T);

YcT = subs(Yc,tau,T);

prog = sosmatrixineq(prog,ST-eps*I,'quadraticMineq');
prog = sosmatrixineq(prog,S0-eps*I,'quadraticMineq');

LMI1 = [diff(S,tau)+A*S+S*A'+Bc1*Yc+Yc.'*Bc1' (Ec*S+Bc2*Yc).';
       (Ec*S+Bc2*Yc) -S];

LMI2 = [A*ST+ST*A'+Bc1*YcT+YcT.'*Bc1'+eps*I (Ec*ST+Bc2*YcT).';
       (Ec*ST+Bc2*YcT) -ST];

LMI3 = [-S0+eps*I (J*ST+Bd1*Yd) (Ed*ST+Bd2*Yd);
        (J*ST+Bd1*Yd).' -ST zeros(n,n);
        (Ed*ST+Bd2*Yd).' zeros(n,n) -ST];

prog = sosmatrixineq(prog,G1,'quadraticMineq');
prog = sosmatrixineq(prog,-LMI1-G1*tau*(T-tau),'quadraticMineq');
prog = sosmatrixineq(prog,-LMI2,'quadraticMineq');
prog = sosmatrixineq(prog,-LMI3,'quadraticMineq');

[prog,info] = sossolve(prog);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

St = sosgetsol(prog,S);
clear S
S = p2s(St);

P = inv(double(subs(S,'tau',T)));
Kc = p2s(sosgetsol(prog,Yc))*inv(S);
Kd = double(sosgetsol(prog,Yd)*P);

return

