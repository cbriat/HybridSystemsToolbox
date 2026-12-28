function [P,PT,info] = ConstantDT_LPV_Stability(A,J,param,T,d,opt)
% Copyright (C)2026 Corentin Briat
% Code associated with the papers
%   "Stability analysis and stabilization of LPV systems with jumps and (piecewise)
%   differentiable parameters using continuous and sampled-data controllers",
%   Nonlinear Analysis: Hybrid Systems, 2021 (Theorem 3), and
%   "Stability analysis and control of a class of LPV systems with piecewise constant
%   parameters", Systems & Control Letters, 2015 (Theorem 1).
%
% Solves the stability analysis problem under a constant dwell-time constraint for the
% LPV system with jumps
%              dx/dt = A(tau,rho(t))*x,    t in (t_k, t_k+1]
%              x(t_k^+) = J(rho(t_k))*x(t_k)
% where t_k = k*T and the parameter trajectory rho(t) may jump at the times t_k.
%
% [P,PT,info] = ConstantDT_LPV_Stability(A,J,param,T,d)
% [P,PT,info] = ConstantDT_LPV_Stability(A,J,param,T,d,opt)
%
%  - A, J, param, d and opt are as in MinDT_LPV_Stability
%  - T is the constant dwell-time value
%  - P is the matrix P(tau,rho) of the Lyapunov function V = x'*P(tau,rho)*x
%  - PT = P(T,rho)
%  - info contains various information about the outcome of the solvers. The problem
%    is solved if info.problem == 0.

if(nargin<5)
    error('Argument missing');
end
if(nargin<6), opt = struct(); end

n = size(A,1);
if(size(A,2)~=n), error('The matrix A must be square'); end
if(any(size(J)~=[n n])), error('The matrix J must be square with the same dimension as A'); end
if(T<=0), error('T must be a positive number'); end

S = lpv_setup(param);
[d,dg,eps,sopts] = lpv_common(d,opt,[{A,J} S.mu]);

%% Code start
pvar tau
I = eye(n);
rho = S.rho;

prog = sosprogram([tau;rho;S.rhop]);

[prog,P] = sospolymatrixvar(prog,monomials([tau;rho],0:d),[n n],'symmetric');
PT = subs(P,tau,T);
P0p = subs(subs(P,tau,0),rho,S.rhop);

% P(T,rho) is positive definite
prog = lpv_psd(prog,PT-eps*I,rho,S.g,S.h,dg);

% Flow condition over [0,T]
ftau = tau*(T-tau);
for(j=1:length(S.mu))
    LMI1 = diff(P,tau)+lpv_drho(P,S,S.mu{j})+A.'*P+P*A;
    prog = lpv_psd(prog,-LMI1,[tau;rho],[{ftau} S.g],S.h,dg);
end

% Jump condition
LMI2 = J.'*P0p*J-PT+eps*I;
prog = lpv_psd(prog,-LMI2,[rho;S.rhop],[S.g S.gp],[S.h S.hp],dg);

[prog,info] = sossolve(prog,sopts);
info.primal_vars = prog.solinfo.x;
info.dual_vars = prog.solinfo.y;
info.problem = 100*info.pinf+10*info.dinf+info.numerr;

P = sosgetsol(prog,P);
PT = subs(P,tau,T);

return
